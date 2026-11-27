"""ChEMBL web-service client.

Design constraints:
  * Paginated, because the endpoints cap at 1000 rows and we need ~18k.
  * Polite: a descriptive generic User-Agent, retry with backoff, no parallel
    hammering. We are a guest on a public EBI service.
  * Cached to disk: the scientific result must not change because someone
    re-ran the script on a different day, and a failed download must never be
    silently replaced by fabricated rows.

Reference: https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any, Iterator

import requests

from . import config
from .provenance import sha256_file, utc_now_iso

#: Generic client identifier. Deliberately carries no personal information.
USER_AGENT = "MoleculeLab/1.0 (educational QSAR portfolio project; python-requests)"

MAX_RETRIES = 5
BACKOFF_BASE_SECONDS = 1.5
REQUEST_TIMEOUT = 60
INTER_PAGE_PAUSE = 0.12


class ChemblError(RuntimeError):
    """Raised when the API cannot be used. Never swallowed into fake data."""


class ChemblClient:
    def __init__(self, api_root: str = config.CHEMBL_API_ROOT) -> None:
        self.api_root = api_root.rstrip("/")
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": USER_AGENT, "Accept": "application/json"})
        self.request_count = 0

    # -- low level ---------------------------------------------------------

    def _get(self, url: str, params: dict[str, Any] | None = None) -> dict[str, Any]:
        last_error: Exception | None = None
        for attempt in range(MAX_RETRIES):
            try:
                response = self.session.get(url, params=params, timeout=REQUEST_TIMEOUT)
                self.request_count += 1
                if response.status_code == 200:
                    return response.json()
                # 429/5xx are transient; back off and retry.
                if response.status_code in (429, 500, 502, 503, 504):
                    last_error = ChemblError(
                        f"HTTP {response.status_code} from {url}"
                    )
                    time.sleep(BACKOFF_BASE_SECONDS * (2**attempt))
                    continue
                # Anything else (e.g. 400 for an unfilterable field) is a bug
                # in our query, not a transient fault. Fail loudly.
                raise ChemblError(
                    f"HTTP {response.status_code} from {url}: {response.text[:300]}"
                )
            except requests.RequestException as exc:
                last_error = exc
                time.sleep(BACKOFF_BASE_SECONDS * (2**attempt))
        raise ChemblError(f"Giving up on {url} after {MAX_RETRIES} attempts: {last_error}")

    def status(self) -> dict[str, Any]:
        """Release version and date — recorded in the manifest for citation."""
        return self._get(f"{self.api_root}/status.json")

    def target(self, target_chembl_id: str) -> dict[str, Any]:
        return self._get(f"{self.api_root}/target/{target_chembl_id}.json")

    # -- pagination --------------------------------------------------------

    def paginate(
        self,
        resource: str,
        collection_key: str,
        params: dict[str, Any],
        progress: bool = True,
    ) -> Iterator[dict[str, Any]]:
        """Yield every record for a filtered collection.

        Follows the API's own `page_meta.next` link rather than computing
        offsets, which keeps us correct if the server changes page size.
        """
        query = dict(params)
        query.setdefault("limit", config.CHEMBL_PAGE_SIZE)
        url: str | None = f"{self.api_root}/{resource}.json"
        total: int | None = None
        fetched = 0

        while url:
            payload = self._get(url, params=query)
            query = {}  # the `next` link already carries the query string

            meta = payload.get("page_meta", {})
            if total is None:
                total = meta.get("total_count")
                if progress:
                    print(f"  {resource}: {total} records to fetch", flush=True)

            records = payload.get(collection_key, [])
            for record in records:
                yield record
            fetched += len(records)

            if progress and total:
                print(f"    {fetched}/{total}", end="\r", flush=True)

            next_path = meta.get("next")
            url = f"https://www.ebi.ac.uk{next_path}" if next_path else None
            if url:
                time.sleep(INTER_PAGE_PAUSE)

        if progress:
            print(f"    {fetched} records fetched           ", flush=True)

        if total is not None and fetched != total:
            raise ChemblError(
                f"Incomplete download for {resource}: got {fetched}, expected {total}. "
                "Refusing to proceed with a partial dataset."
            )


# -- snapshot persistence --------------------------------------------------


def write_snapshot(
    records: list[dict[str, Any]],
    path: str | Path,
    meta: dict[str, Any],
) -> dict[str, Any]:
    """Persist a raw API snapshot with retrieval metadata and a digest.

    The digest is what makes the downstream analysis auditable: curation is a
    pure function of (snapshot bytes, config), and both are hashed.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    document = {
        "retrieved_utc": utc_now_iso(),
        "record_count": len(records),
        **meta,
        "records": records,
    }
    path.write_text(json.dumps(document, separators=(",", ":"), sort_keys=True))
    return {
        "path": str(path),
        "record_count": len(records),
        "sha256": sha256_file(path),
        "retrieved_utc": document["retrieved_utc"],
    }


def read_snapshot(path: str | Path) -> dict[str, Any]:
    path = Path(path)
    if not path.exists():
        raise ChemblError(
            f"No cached snapshot at {path}. Run `make fetch` first. "
            "This pipeline never substitutes synthetic data for a missing download."
        )
    return json.loads(path.read_text())


# -- assay eligibility -----------------------------------------------------


def assay_is_eligible(assay: dict[str, Any]) -> tuple[bool, str]:
    """Decide whether one assay measures our defined endpoint.

    Returns (eligible, reason). The reason is kept for every rejected assay so
    the UI can show a truthful exclusion funnel rather than a bare total.

    See DECISIONS.md D2: these four conditions are exactly the ones the
    /activity endpoint cannot express, which is why this join exists.
    """
    if assay.get("confidence_score") != config.REQUIRED_CONFIDENCE_SCORE:
        score = assay.get("confidence_score")
        return False, f"confidence_score={score} (need {config.REQUIRED_CONFIDENCE_SCORE}, direct assignment)"
    if assay.get("relationship_type") != config.REQUIRED_RELATIONSHIP_TYPE:
        return False, f"relationship_type={assay.get('relationship_type')} (need D, direct)"
    bao = assay.get("bao_format")
    if bao != config.REQUIRED_BAO_FORMAT:
        label = config.REJECTED_BAO_FORMATS.get(bao, bao)
        return False, f"bao_format={bao} ({label}), need single protein format"
    if assay.get("assay_type") != config.REQUIRED_ASSAY_TYPE:
        return False, f"assay_type={assay.get('assay_type')} (need B)"
    if assay.get("variant_sequence"):
        return False, "assay has a variant sequence (mutant protein)"
    return True, "eligible"
