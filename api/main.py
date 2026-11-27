"""FastAPI prediction service.

Security posture (DECISIONS.md D10):
  * The model artifact is loaded from a trusted local path chosen by the
    operator. No user-supplied data is ever unpickled.
  * SMILES input is length-bounded, parsed server-side, element-whitelisted
    and size-capped before it reaches the model.
  * No arbitrary URL fetching, no file uploads, no code execution.
  * Fixed-window rate limiting per client; LRU cache for repeated queries.

Run:
    uv run uvicorn api.main:app --reload --port 8000
"""

from __future__ import annotations

import json
import os
import pickle
import sys
import time
from collections import OrderedDict, defaultdict
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any, AsyncIterator

from fastapi import FastAPI, HTTPException, Request, status
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field, field_validator

# Starlette renamed this constant; support both names so the service runs on
# either version without emitting a deprecation warning.
HTTP_422_UNPROCESSABLE = getattr(
    status, "HTTP_422_UNPROCESSABLE_CONTENT", None
) or status.HTTP_422_UNPROCESSABLE_ENTITY

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from moleculelab import config, features  # noqa: E402
from moleculelab.applicability import TrainingReference, assess_domain  # noqa: E402
from moleculelab.curate import (  # noqa: E402
    StandardizationError,
    compute_descriptors,
    pic50_to_ic50_nm,
    standardize_smiles,
)

ARTIFACTS = ROOT / "artifacts"


# ==========================================================================
# Model loading
# ==========================================================================


class ModelBundle:
    """The loaded model plus everything needed to contextualise a prediction."""

    def __init__(self, payload: dict[str, Any]) -> None:
        self.run_id: str = payload["run_id"]
        self.model = payload["model"]
        self.model_name: str = payload["model_name"]
        self.model_params: dict[str, Any] = payload["model_params"]
        self.feature_spec: dict[str, Any] = payload["feature_spec"]
        self.conformal: dict[str, Any] = payload["conformal"]
        self.errors_by_novelty: list[dict[str, Any]] = payload["errors_by_novelty"]
        reference = payload["training_reference"]
        self.reference = TrainingReference(
            smiles=reference["smiles"],
            molecule_ids=reference["molecule_chembl_ids"],
            pic50=reference["pic50"],
            n_measurements=reference["n_measurements"],
        )

    @property
    def feature_spec_matches_runtime(self) -> bool:
        """Guard against serving predictions from a mismatched feature space."""
        runtime = features.fingerprint_spec()
        return all(
            self.feature_spec.get(key) == runtime.get(key)
            for key in ("radius", "n_bits", "include_chirality")
        )


def _resolve_model_path() -> Path | None:
    """Locate the model artifact. Operator-controlled, never client-controlled."""
    override = os.environ.get("MOLECULELAB_MODEL_PATH")
    if override:
        candidate = Path(override).resolve()
        # Refuse anything outside the repository: a path traversal via env var
        # is still a path traversal.
        if not str(candidate).startswith(str(ROOT.resolve())):
            raise RuntimeError(
                f"MOLECULELAB_MODEL_PATH must point inside {ROOT}; got {candidate}"
            )
        return candidate if candidate.exists() else None

    index = ARTIFACTS / "manifest.json"
    if index.exists():
        run_id = json.loads(index.read_text()).get("latest_run_id")
        if run_id:
            candidate = ARTIFACTS / run_id / "model.pkl"
            if candidate.exists():
                return candidate

    runs = sorted(
        (p for p in ARTIFACTS.glob("*/model.pkl")), key=lambda p: p.parent.name
    )
    return runs[-1] if runs else None


MODEL: ModelBundle | None = None
MODEL_LOAD_ERROR: str | None = None


def load_model() -> None:
    global MODEL, MODEL_LOAD_ERROR
    try:
        path = _resolve_model_path()
        if path is None:
            MODEL_LOAD_ERROR = (
                "No trained model artifact found. Run `make train` to produce one."
            )
            return
        with open(path, "rb") as handle:
            MODEL = ModelBundle(pickle.load(handle))
        if not MODEL.feature_spec_matches_runtime:
            MODEL_LOAD_ERROR = (
                "The saved model's feature specification does not match the runtime "
                "fingerprint settings. Refusing to serve predictions from a mismatched "
                "feature space."
            )
            MODEL = None
            return
        MODEL_LOAD_ERROR = None
        print(
            f"Loaded model {MODEL.model_name} from run {MODEL.run_id} "
            f"({len(MODEL.reference)} training reference compounds)",
            flush=True,
        )
    except Exception as exc:  # noqa: BLE001 - must not take the service down
        MODEL_LOAD_ERROR = f"Failed to load model: {type(exc).__name__}: {exc}"
        MODEL = None


# ==========================================================================
# Rate limiting
# ==========================================================================

_REQUEST_LOG: dict[str, list[float]] = defaultdict(list)


def check_rate_limit(client_key: str) -> None:
    now = time.monotonic()
    window_start = now - config.RATE_LIMIT_WINDOW_SECONDS
    recent = [t for t in _REQUEST_LOG[client_key] if t >= window_start]
    _REQUEST_LOG[client_key] = recent
    if len(recent) >= config.RATE_LIMIT_REQUESTS:
        raise HTTPException(
            status_code=status.HTTP_429_TOO_MANY_REQUESTS,
            detail=(
                f"Rate limit exceeded: {config.RATE_LIMIT_REQUESTS} requests per "
                f"{config.RATE_LIMIT_WINDOW_SECONDS}s. This is a small public demo service."
            ),
        )
    _REQUEST_LOG[client_key].append(now)


# ==========================================================================
# Prediction cache
# ==========================================================================

_CACHE: OrderedDict[str, dict[str, Any]] = OrderedDict()


def cache_get(key: str) -> dict[str, Any] | None:
    if key in _CACHE:
        _CACHE.move_to_end(key)
        return _CACHE[key]
    return None


def cache_put(key: str, value: dict[str, Any]) -> None:
    _CACHE[key] = value
    _CACHE.move_to_end(key)
    while len(_CACHE) > config.PREDICTION_CACHE_SIZE:
        _CACHE.popitem(last=False)


# ==========================================================================
# Schemas
# ==========================================================================


class PredictRequest(BaseModel):
    smiles: str = Field(
        ...,
        min_length=1,
        max_length=config.MAX_SMILES_LENGTH,
        description="A single SMILES string.",
        examples=["COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"],
    )

    @field_validator("smiles")
    @classmethod
    def no_control_characters(cls, value: str) -> str:
        cleaned = value.strip()
        if not cleaned:
            raise ValueError("SMILES must not be blank")
        if any(ord(ch) < 32 or ord(ch) == 127 for ch in cleaned):
            raise ValueError("SMILES must not contain control characters")
        return cleaned


class ErrorResponse(BaseModel):
    error: str
    detail: str
    kind: str


# ==========================================================================
# Application
# ==========================================================================

@asynccontextmanager
async def lifespan(_: FastAPI) -> AsyncIterator[None]:
    """Load the model once at startup rather than per request.

    The training reference set holds ~3,400 precomputed fingerprints, so
    loading it per request would dominate the response time.
    """
    load_model()
    yield


app = FastAPI(
    title="MoleculeLab prediction API",
    version="1.0.0",
    description=(
        "Retrospective pIC50 prediction for human EGFR (CHEMBL203 / P00533) from "
        "Morgan fingerprints. Educational project; not for clinical or design use."
    ),
    lifespan=lifespan,
)

# Local development origins only, on any port, because Vite picks a free port
# and pinning one makes the UI silently fall back to its offline mode. This is
# deliberately a loopback-only pattern rather than a wildcard: the service is a
# local tool, credentials are never sent, and no remote origin is accepted.
# An explicit list for a real deployment belongs in MOLECULELAB_CORS_ORIGINS.
LOCALHOST_ORIGIN_PATTERN = r"^http://(localhost|127\.0\.0\.1)(:\d+)?$"

_configured_origins = [
    origin.strip()
    for origin in os.environ.get("MOLECULELAB_CORS_ORIGINS", "").split(",")
    if origin.strip()
]

app.add_middleware(
    CORSMiddleware,
    allow_origins=_configured_origins,
    allow_origin_regex=None if _configured_origins else LOCALHOST_ORIGIN_PATTERN,
    allow_credentials=False,
    allow_methods=["GET", "POST"],
    allow_headers=["Content-Type"],
)


@app.get("/api/health")
def health() -> dict[str, Any]:
    """Report which run is serving predictions, so the UI can match run_ids."""
    if MODEL is None:
        return {
            "status": "model_unavailable",
            "detail": MODEL_LOAD_ERROR,
            "run_id": None,
        }
    return {
        "status": "ok",
        "run_id": MODEL.run_id,
        "model_name": MODEL.model_name,
        "model_params": MODEL.model_params,
        "feature_spec": MODEL.feature_spec,
        "n_training_reference": len(MODEL.reference),
        "conformal": {
            "half_width_log_units": MODEL.conformal["half_width"],
            "nominal_coverage": MODEL.conformal["nominal_coverage"],
            "empirical_coverage_overall": MODEL.conformal.get("empirical_coverage_overall"),
            "assumption": MODEL.conformal["assumption"],
        },
        "bounds": {
            "max_smiles_length": config.MAX_SMILES_LENGTH,
            "max_heavy_atoms": config.MAX_HEAVY_ATOMS,
            "rate_limit_requests": config.RATE_LIMIT_REQUESTS,
            "rate_limit_window_seconds": config.RATE_LIMIT_WINDOW_SECONDS,
        },
    }


@app.post("/api/predict")
def predict(payload: PredictRequest, request: Request) -> dict[str, Any]:
    """Predict pIC50 for one molecule, with its applicability-domain context."""
    client_key = request.client.host if request.client else "unknown"
    check_rate_limit(client_key)

    if MODEL is None:
        raise HTTPException(
            status_code=status.HTTP_503_SERVICE_UNAVAILABLE,
            detail={
                "error": "model_unavailable",
                "detail": MODEL_LOAD_ERROR or "No model loaded.",
                "kind": "service",
            },
        )

    started = time.monotonic()

    # --- standardize (this is also the input validation) -----------------
    try:
        standardized = standardize_smiles(payload.smiles)
    except StandardizationError as exc:
        raise HTTPException(
            status_code=HTTP_422_UNPROCESSABLE,
            detail={
                "error": "invalid_structure",
                "detail": str(exc),
                "kind": "input",
                "allowed_elements": sorted(config.ALLOWED_ELEMENTS),
                "max_heavy_atoms": config.MAX_HEAVY_ATOMS,
            },
        ) from exc

    cached = cache_get(standardized.smiles)
    if cached is not None:
        return {**cached, "cached": True}

    if time.monotonic() - started > config.PREDICT_TIMEOUT_SECONDS:
        raise HTTPException(
            status_code=status.HTTP_504_GATEWAY_TIMEOUT,
            detail={
                "error": "timeout",
                "detail": f"Processing exceeded {config.PREDICT_TIMEOUT_SECONDS}s.",
                "kind": "service",
            },
        )

    # --- predict ---------------------------------------------------------
    try:
        X = features.featurize_smiles([standardized.smiles])
        predicted = float(MODEL.model.predict(X)[0])
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail={
                "error": "prediction_failed",
                "detail": f"{type(exc).__name__}",
                "kind": "service",
            },
        ) from exc

    # --- applicability domain --------------------------------------------
    assessment = assess_domain(
        standardized.smiles,
        MODEL.reference,
        bin_error_table=MODEL.errors_by_novelty,
    )

    half_width = float(MODEL.conformal["half_width"])
    interval_note = (
        "Split-conformal interval calibrated on the validation split. "
        + MODEL.conformal["assumption"]
    )
    bin_coverage = next(
        (
            row
            for row in MODEL.conformal.get("coverage_by_bin", [])
            if row.get("label") == assessment.novelty_bin
        ),
        None,
    )

    is_training_compound = any(
        analog.tanimoto >= 0.9999 for analog in assessment.nearest_analogs
    )

    mol = features.mol_from_smiles(standardized.smiles)
    response = {
        "run_id": MODEL.run_id,
        "model_name": MODEL.model_name,
        "input_smiles": payload.smiles,
        "standardized_smiles": standardized.smiles,
        "inchikey": standardized.inchikey,
        "standardization": {
            "salt_or_counterion_removed": standardized.had_multiple_fragments,
            "charge_neutralised": standardized.was_charged,
            "has_stereocentres": standardized.has_stereocentres,
            "note": (
                "Stereochemistry is retained; salts are reduced to the largest organic "
                "fragment; formal charges are neutralised."
            ),
        },
        "prediction": {
            "pic50": round(predicted, 4),
            "indicative_ic50_nm": round(pic50_to_ic50_nm(predicted), 1),
            "units": "pIC50 (log10 units); higher means more potent",
            "interval_low_pic50": round(predicted - half_width, 4),
            "interval_high_pic50": round(predicted + half_width, 4),
            "interval_nominal_coverage": MODEL.conformal["nominal_coverage"],
            "interval_note": interval_note,
            "interval_measured_coverage_in_this_band": (
                bin_coverage.get("empirical_coverage") if bin_coverage else None
            ),
        },
        "applicability_domain": assessment.to_dict(),
        "is_exact_training_compound": is_training_compound,
        "descriptors": compute_descriptors(mol),
        "descriptor_units": config.DESCRIPTOR_SPEC,
        "fingerprint": {
            "n_bits_set": int(X[0].sum()),
            "n_bits_total": config.MORGAN_NBITS,
            "on_bits": features.on_bits(standardized.smiles)[:200],
            "example_environments": features.bit_environments(standardized.smiles),
            "note": MODEL.feature_spec["note"],
        },
        "svg": _depict(standardized.smiles),
        "disclaimer": (
            "Retrospective biochemical IC50 estimate against wild-type EGFR only. Not "
            "cellular potency, selectivity, safety, efficacy, or advice to make or use "
            "this compound."
        ),
        "elapsed_ms": round(1000 * (time.monotonic() - started), 2),
        "cached": False,
    }

    if is_training_compound:
        response["prediction"]["training_hit_note"] = (
            "This molecule is in the model's training set. The prediction reflects "
            "memorised chemistry and is not prospective validation."
        )

    cache_put(standardized.smiles, response)
    return response


def _depict(smiles: str) -> str:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(320, 240)
    drawer.drawOptions().clearBackground = True
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText().replace(
        "<?xml version='1.0' encoding='iso-8859-1'?>\n", ""
    )


@app.exception_handler(HTTPException)
def http_exception_handler(request: Request, exc: HTTPException) -> JSONResponse:
    """Return typed errors, never a stack trace."""
    detail = exc.detail
    if isinstance(detail, dict):
        return JSONResponse(status_code=exc.status_code, content=detail)
    return JSONResponse(
        status_code=exc.status_code,
        content={"error": "request_failed", "detail": str(detail), "kind": "request"},
    )
