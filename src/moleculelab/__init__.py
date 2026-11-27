"""MoleculeLab — a scientifically honest QSAR workbench for human EGFR.

Retrospective prediction of biochemical IC50 from molecular fingerprints, with
scaffold-aware validation and an explicit applicability domain.

This package computes science. It makes no clinical, efficacy or safety claims;
see DECISIONS.md D11.
"""

__version__ = "1.0.0"

from . import (  # noqa: F401
    applicability,
    chembl,
    config,
    curate,
    evaluate,
    features,
    models,
    provenance,
    splits,
)
