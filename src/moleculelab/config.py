"""Frozen configuration for the MoleculeLab pipeline.

Every scientific constant lives here so that a reviewer can see the whole set of
choices in one place, and so that nothing can be quietly tuned against the test
set from inside a model script.

Rationale for each value is in DECISIONS.md.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any

SCHEMA_VERSION = "1.0.0"

# --------------------------------------------------------------------------
# Target definition (D1) — verified against the live API, see
# docs/feasibility_audit.md. A proposed ID is not proof; these were checked.
# --------------------------------------------------------------------------

TARGET_CHEMBL_ID = "CHEMBL203"
TARGET_UNIPROT = "P00533"
TARGET_NAME = "Epidermal growth factor receptor"
TARGET_ORGANISM = "Homo sapiens"
TARGET_TAX_ID = 9606

CHEMBL_API_ROOT = "https://www.ebi.ac.uk/chembl/api/data"
CHEMBL_PAGE_SIZE = 1000  # API maximum

# --------------------------------------------------------------------------
# Endpoint eligibility (D2)
# --------------------------------------------------------------------------

#: Filters applied server-side on /activity.
ACTIVITY_FILTERS: dict[str, str] = {
    "target_chembl_id": TARGET_CHEMBL_ID,
    "standard_type": "IC50",
    "standard_units": "nM",
    "standard_relation": "=",
    "assay_type": "B",
    "standard_value__gt": "0",
    "data_validity_comment__isnull": "true",
    "target_organism": TARGET_ORGANISM,
}

#: Assay-level eligibility. These fields are NOT filterable on /activity
#: (the API rejects `bao_format`), so they are enforced by joining the
#: assay snapshot — see DECISIONS.md D2 and feasibility_audit.md A6.
REQUIRED_CONFIDENCE_SCORE = 9  # "Direct single protein target assigned"
REQUIRED_RELATIONSHIP_TYPE = "D"  # Direct, not Homologous
REQUIRED_BAO_FORMAT = "BAO_0000357"  # single protein format (biochemical)
REQUIRED_ASSAY_TYPE = "B"  # Binding

#: Formats explicitly rejected, kept here so the UI can name them.
REJECTED_BAO_FORMATS = {
    "BAO_0000219": "cell-based format",
    "BAO_0000221": "tissue-based format",
    "BAO_0000019": "assay format (unspecified)",
}

# --------------------------------------------------------------------------
# Curation (D5, D6)
# --------------------------------------------------------------------------

#: Elements permitted in a curated structure. Anything else (metals, boron,
#: rare halogens) is outside the chemical space the fingerprint was built on,
#: so a prediction for it would be unsupported extrapolation.
ALLOWED_ELEMENTS: frozenset[str] = frozenset(
    {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Se", "Br", "I"}
)

#: Replicate spread above which a compound's measurements are judged to be
#: measuring different things. Pre-specified; never tuned (D6).
DISCORDANCE_LOG_THRESHOLD = 1.5

#: Sanity bounds on pIC50. 1 pM (pIC50 12) and 1 M (pIC50 0) bracket anything
#: physically meaningful for a kinase inhibitor assay.
PIC50_MIN = 0.0
PIC50_MAX = 12.0

#: Largest tolerated disagreement with ChEMBL's own pchembl_value before we
#: treat our conversion as suspect (purely a self-check, 0.01 is rounding).
PCHEMBL_CROSSCHECK_TOLERANCE = 0.011

# --------------------------------------------------------------------------
# Features (D7)
# --------------------------------------------------------------------------

MORGAN_RADIUS = 2
MORGAN_NBITS = 2048
MORGAN_USE_CHIRALITY = True  # consistent with retaining stereo (D5)

#: Descriptors reported alongside the fingerprint, with units, for the UI.
DESCRIPTOR_SPEC: dict[str, str] = {
    "mol_weight": "g/mol",
    "logp_crippen": "dimensionless (Wildman-Crippen cLogP)",
    "tpsa": "Å²",
    "num_h_donors": "count",
    "num_h_acceptors": "count",
    "num_rotatable_bonds": "count",
    "num_aromatic_rings": "count",
    "fraction_csp3": "fraction",
    "heavy_atom_count": "count",
}

#: Label for molecules whose Bemis-Murcko scaffold is empty (no ring system).
ACYCLIC_SCAFFOLD_KEY = "__ACYCLIC__"

# --------------------------------------------------------------------------
# Splits (D7)
# --------------------------------------------------------------------------

SPLIT_FRACTIONS = {"train": 0.70, "valid": 0.15, "test": 0.15}
SPLIT_SEED = 20260127
CV_FOLDS = 5

# --------------------------------------------------------------------------
# Models (D8)
# --------------------------------------------------------------------------

MODEL_SEED = 20260127

#: Hyper-parameter grids, searched with grouped CV on the training split only.
MODEL_GRIDS: dict[str, dict[str, list[Any]]] = {
    "ridge": {"alpha": [0.1, 1.0, 10.0, 100.0]},
    "knn": {"n_neighbors": [1, 3, 5, 10], "weights": ["distance"]},
    "random_forest": {
        "n_estimators": [500],
        "max_features": ["sqrt", 0.1],
        "min_samples_leaf": [1, 2],
    },
    "hist_gbdt": {
        "max_iter": [300],
        "learning_rate": [0.05, 0.1],
        "max_leaf_nodes": [31, 63],
    },
}

# --------------------------------------------------------------------------
# Applicability domain (D9)
# --------------------------------------------------------------------------

#: Max-Tanimoto-to-training bands. Fixed before evaluation, never tuned.
#: Edges are upper-exclusive except the last.
NOVELTY_BINS: list[tuple[float, float, str]] = [
    (0.0, 0.40, "very novel"),
    (0.40, 0.55, "novel"),
    (0.55, 0.70, "related"),
    (0.70, 0.85, "close analogue"),
    (0.85, 1.01, "near-duplicate"),
]

#: Similarity at or above which we warn that the query is essentially a
#: training compound and the prediction is near-memorisation, not prediction.
NEAR_DUPLICATE_THRESHOLD = 0.85

#: Below this, the UI shows an out-of-domain warning.
OUT_OF_DOMAIN_THRESHOLD = 0.40

N_NEAREST_ANALOGS = 5

CONFORMAL_ALPHA = 0.10  # target 90% coverage

# --------------------------------------------------------------------------
# API service bounds (D10)
# --------------------------------------------------------------------------

MAX_SMILES_LENGTH = 400
MAX_HEAVY_ATOMS = 150
PREDICT_TIMEOUT_SECONDS = 5.0
RATE_LIMIT_REQUESTS = 60
RATE_LIMIT_WINDOW_SECONDS = 60
PREDICTION_CACHE_SIZE = 512

#: Numerical tolerance for the determinism guarantee.
DETERMINISM_TOLERANCE = 1e-9


@dataclass(frozen=True)
class PipelineConfig:
    """Snapshot of the configuration actually used for one run."""

    schema_version: str = SCHEMA_VERSION
    target_chembl_id: str = TARGET_CHEMBL_ID
    target_uniprot: str = TARGET_UNIPROT
    activity_filters: dict[str, str] = field(
        default_factory=lambda: dict(ACTIVITY_FILTERS)
    )
    required_confidence_score: int = REQUIRED_CONFIDENCE_SCORE
    required_bao_format: str = REQUIRED_BAO_FORMAT
    morgan_radius: int = MORGAN_RADIUS
    morgan_nbits: int = MORGAN_NBITS
    morgan_use_chirality: bool = MORGAN_USE_CHIRALITY
    discordance_log_threshold: float = DISCORDANCE_LOG_THRESHOLD
    split_fractions: dict[str, float] = field(
        default_factory=lambda: dict(SPLIT_FRACTIONS)
    )
    split_seed: int = SPLIT_SEED
    model_seed: int = MODEL_SEED
    cv_folds: int = CV_FOLDS
    conformal_alpha: float = CONFORMAL_ALPHA

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
