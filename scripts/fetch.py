#!/usr/bin/env python3
"""Download the raw ChEMBL snapshots for the configured target.

Writes two files plus a retrieval record:
    data/raw/assays_<TARGET>.json       all assays for the target
    data/raw/activities_<TARGET>.json   activities matching the server-side filters
    data/raw/retrieval.json             release version, counts, SHA-256 digests

If the download fails this script exits non-zero and writes nothing. It never
substitutes synthetic or partial data — see the operating protocol in BRIEF.md.

Usage:
    uv run python scripts/fetch.py [--force]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from moleculelab import config  # noqa: E402
from moleculelab.chembl import ChemblClient, ChemblError, write_snapshot  # noqa: E402
from moleculelab.provenance import utc_now_iso  # noqa: E402

RAW_DIR = ROOT / "data" / "raw"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--force", action="store_true", help="re-download even if snapshots exist"
    )
    args = parser.parse_args()

    target = config.TARGET_CHEMBL_ID
    assay_path = RAW_DIR / f"assays_{target}.json"
    activity_path = RAW_DIR / f"activities_{target}.json"
    retrieval_path = RAW_DIR / "retrieval.json"

    if assay_path.exists() and activity_path.exists() and not args.force:
        print(f"Snapshots already present in {RAW_DIR}. Use --force to re-download.")
        return 0

    client = ChemblClient()

    print("Checking API status ...")
    status = client.status()
    if status.get("status") != "UP":
        print(f"ERROR: ChEMBL reports status={status.get('status')!r}", file=sys.stderr)
        return 1
    release = status.get("chembl_db_version")
    release_date = status.get("chembl_release_date")
    print(f"  {release} (released {release_date}), {status.get('activities')} activities total")

    print(f"Verifying target {target} ...")
    target_record = client.target(target)
    accessions = [
        c.get("accession") for c in target_record.get("target_components", []) if c.get("accession")
    ]
    checks = {
        "target_type is SINGLE PROTEIN": target_record.get("target_type") == "SINGLE PROTEIN",
        "organism is Homo sapiens": target_record.get("organism") == config.TARGET_ORGANISM,
        f"UniProt {config.TARGET_UNIPROT} present": config.TARGET_UNIPROT in accessions,
    }
    for label, passed in checks.items():
        print(f"  [{'OK' if passed else 'FAIL'}] {label}")
    if not all(checks.values()):
        print(
            "ERROR: the configured target does not match its expected identity. "
            "Refusing to build a dataset on an unverified target.",
            file=sys.stderr,
        )
        return 1
    print(f"  {target_record.get('pref_name')} / {', '.join(accessions)}")

    try:
        print("Fetching assays (needed for the eligibility join) ...")
        assays = list(
            client.paginate("assay", "assays", {"target_chembl_id": target})
        )
        assay_meta = write_snapshot(
            assays,
            assay_path,
            {
                "resource": "assay",
                "filters": {"target_chembl_id": target},
                "chembl_release": release,
                "chembl_release_date": release_date,
            },
        )
        print(f"  wrote {assay_meta['record_count']} assays, sha256={assay_meta['sha256'][:16]}...")

        print("Fetching activities ...")
        activities = list(
            client.paginate("activity", "activities", dict(config.ACTIVITY_FILTERS))
        )
        activity_meta = write_snapshot(
            activities,
            activity_path,
            {
                "resource": "activity",
                "filters": dict(config.ACTIVITY_FILTERS),
                "chembl_release": release,
                "chembl_release_date": release_date,
            },
        )
        print(
            f"  wrote {activity_meta['record_count']} activities, "
            f"sha256={activity_meta['sha256'][:16]}..."
        )
    except ChemblError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("No snapshot written. Fix the problem and re-run; do not proceed.", file=sys.stderr)
        return 1

    retrieval_path.write_text(
        json.dumps(
            {
                "retrieved_utc": utc_now_iso(),
                "api_root": config.CHEMBL_API_ROOT,
                "chembl_release": release,
                "chembl_release_date": release_date,
                "api_status": status,
                "target": {
                    "target_chembl_id": target,
                    "pref_name": target_record.get("pref_name"),
                    "target_type": target_record.get("target_type"),
                    "organism": target_record.get("organism"),
                    "accessions": accessions,
                    "identity_checks": checks,
                },
                "activity_filters": dict(config.ACTIVITY_FILTERS),
                "snapshots": {"assays": assay_meta, "activities": activity_meta},
                "http_requests_made": client.request_count,
                "license_note": (
                    "ChEMBL data is released under CC BY-SA 3.0. Raw snapshots are not "
                    "redistributed in this repository; run this script to regenerate them."
                ),
            },
            indent=2,
        )
        + "\n"
    )
    print(f"\nRetrieval record: {retrieval_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
