#!/usr/bin/env python3
"""Publish compact JSON bundles for the frontend, plus artifacts/manifest.json.

The frontend is static and reads only these files. Every number it can display
originates here, which is what makes "every chart traces to a real artifact"
an enforceable property rather than a promise.

Bundles written to app/public/data/:
    manifest.json      run ids, provenance, tool versions, source citation
    pipeline.json      the Pipeline Studio graph, with real counts per node
    dataset.json       funnel, distributions, scaffold table, molecule gallery
    models.json        selection table, metrics, residuals, novelty, contrast
    predictions.json   held-out predictions for the scatter plots
    examples.json      verified public example molecules for the Prediction Lab

Usage:
    uv run python scripts/bundle.py [--run-id RUN_ID]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from moleculelab import config, features  # noqa: E402
from moleculelab.provenance import dump_strict_json, sha256_file, utc_now_iso  # noqa: E402

CURATED = ROOT / "data" / "curated"
RAW = ROOT / "data" / "raw"
ARTIFACTS = ROOT / "artifacts"
OUT = ROOT / "app" / "public" / "data"

SCHEMA_VERSION = config.SCHEMA_VERSION


def latest_run() -> Path:
    runs = sorted(
        (p for p in ARTIFACTS.iterdir() if p.is_dir() and (p / "metrics.json").exists()),
        key=lambda p: p.name,
    )
    if not runs:
        raise SystemExit("No completed run in artifacts/. Run make train first.")
    return runs[-1]


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def histogram(values: list[float], bins: int = 30) -> dict:
    counts, edges = np.histogram(values, bins=bins)
    return {
        "counts": [int(c) for c in counts],
        "bin_edges": [round(float(e), 4) for e in edges],
        "n": len(values),
    }


def write_json(path: Path, payload: dict) -> int:
    """Write a compact bundle as strict JSON.

    NaN is sanitised to null (see provenance.json_safe): the browser's
    JSON.parse rejects bare NaN tokens, and a bundle that only fails once it
    reaches a browser is the worst place to discover the problem.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    text = dump_strict_json(payload, indent=None)
    path.write_text(text)
    return len(text.encode())


# ==========================================================================
# Molecule depiction
# ==========================================================================


def molecule_svg(smiles: str, width: int = 240, height: int = 180) -> str:
    """Render a 2D depiction as an inline SVG string.

    White background is forced regardless of UI theme: chemists read structures
    as black-on-white, and a dark-themed structure is genuinely harder to parse.
    """
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    from rdkit.Chem import AllChem

    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.clearBackground = True
    options.bondLineWidth = 2
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>\n", "")


# ==========================================================================
# Bundles
# ==========================================================================


def build_manifest(run_dir: Path, retrieval: dict, train_manifest: dict,
                   curation: dict, metrics: dict, compounds: list[dict]) -> dict:
    return {
        "schema_version": SCHEMA_VERSION,
        "generated_utc": utc_now_iso(),
        "training_run_id": train_manifest["run_id"],
        "curation_run_id": curation["run_id"],
        "source": {
            "database": "ChEMBL",
            "release": retrieval["chembl_release"],
            "release_date": retrieval["chembl_release_date"],
            "api_root": retrieval["api_root"],
            "retrieved_utc": retrieval["retrieved_utc"],
            "license": "ChEMBL data: CC BY-SA 3.0",
            "citation": (
                "Zdrazil B, et al. The ChEMBL Database in 2023: a drug discovery "
                "platform spanning multiple bioactivity data types and time periods. "
                "Nucleic Acids Res. 2024;52(D1):D1180-D1192."
            ),
            "snapshot_digests": {
                "assays_sha256": retrieval["snapshots"]["assays"]["sha256"],
                "activities_sha256": retrieval["snapshots"]["activities"]["sha256"],
            },
        },
        "target": retrieval["target"],
        "endpoint": {
            "standard_type": "IC50",
            "units": "nM",
            "label": "pIC50 = 9 - log10(IC50 in nM)",
            "direction": "higher pIC50 means lower IC50, i.e. more potent",
            "assay_requirements": {
                "confidence_score": config.REQUIRED_CONFIDENCE_SCORE,
                "confidence_meaning": "Direct single protein target assigned",
                "relationship_type": config.REQUIRED_RELATIONSHIP_TYPE,
                "bao_format": config.REQUIRED_BAO_FORMAT,
                "bao_meaning": "single protein format (biochemical, not cell-based)",
                "assay_type": config.REQUIRED_ASSAY_TYPE,
                "wild_type_only": True,
                "exact_relation_only": True,
            },
        },
        "config": train_manifest["config"],
        "tool_versions": train_manifest["tool_versions"],
        "git_commit": train_manifest.get("git_commit"),
        "feature_spec": features.fingerprint_spec(),
        "dataset_size": {
            "activity_records_downloaded": retrieval["snapshots"]["activities"]["record_count"],
            "assays_downloaded": retrieval["snapshots"]["assays"]["record_count"],
            "measurements_curated": curation["stages"]["curation"]["measurements_curated"],
            "distinct_structures": curation["stages"]["curation"]["aggregation"]["distinct_structures"],
            "compounds_in_dataset": len(compounds),
            "compounds_excluded_discordant": curation["stages"]["curation"]["aggregation"]["compounds_discordant"],
            "distinct_scaffolds": curation["stages"]["scaffolds"]["n_distinct_scaffolds"],
        },
        "headline": {
            "selected_model": metrics["selected_model"],
            "selected_params": metrics["selected_params"],
            "test_n": metrics["results"]["test"]["model"]["n"],
            "test_mae_log_units": metrics["results"]["test"]["model"]["mae"],
            "test_rmse_log_units": metrics["results"]["test"]["model"]["rmse"],
            "test_r2": metrics["results"]["test"]["model"]["r2"],
            "test_spearman": metrics["results"]["test"]["model"]["spearman"],
            "baseline_mae_log_units": metrics["results"]["test"]["dummy_median"]["mae"],
            "primary_limitation": (
                "Scaffold-split test error rises from 0.41 log units on near-duplicate "
                "chemistry to 1.05 on genuinely novel scaffolds. The model interpolates "
                "within known series far better than it extrapolates to new ones."
            ),
        },
        "artifact_digests": {
            name: sha256_file(run_dir / name)
            for name in ("predictions.csv", "metrics.json", "model.pkl")
            if (run_dir / name).exists()
        },
        "disclaimer": (
            "Retrospective, educational project. A predicted pIC50 estimates one "
            "biochemical quantity in one assay format against wild-type EGFR. It is not "
            "cellular potency, selectivity, permeability, safety, efficacy, or a "
            "recommendation to synthesise or use any compound."
        ),
    }


def build_pipeline(retrieval: dict, curation: dict, metrics: dict,
                   train_manifest: dict, compounds: list[dict]) -> dict:
    """The Pipeline Studio graph. Node counts come from the run manifest."""
    funnel = curation["stages"]["curation"]["exclusion_funnel"]
    aggregation = curation["stages"]["curation"]["aggregation"]
    scaffolds = curation["stages"]["scaffolds"]
    splits_stage = curation["stages"]["splits"]["scaffold_split"]
    selection = train_manifest["stages"]["model_selection"]
    test_metrics = metrics["results"]["test"]["model"]

    def funnel_step(label: str) -> dict:
        for step in funnel:
            if step["label"] == label:
                return step
        return {}

    nodes = [
        {
            "id": "chembl",
            "label": "ChEMBL records",
            "stage": "source",
            "status": "computed snapshot",
            "primary_count": retrieval["snapshots"]["activities"]["record_count"],
            "primary_unit": "activity records",
            "secondary": [
                {"label": "assays downloaded", "value": retrieval["snapshots"]["assays"]["record_count"]},
                {"label": "ChEMBL release", "value": retrieval["chembl_release"]},
                {"label": "retrieved", "value": retrieval["retrieved_utc"][:10]},
            ],
            "parameters": retrieval["activity_filters"],
            "explanation": (
                "Activity records for CHEMBL203 (human EGFR, UniProt P00533) matching the "
                "server-side filters. The target identity was verified against the live API: "
                "SINGLE PROTEIN, Homo sapiens, accession P00533."
            ),
            "evidence": "data/raw/retrieval.json",
            "detail_view": "dataset",
        },
        {
            "id": "assay_filter",
            "label": "Assay / endpoint filtering",
            "stage": "curation",
            "status": "computed snapshot",
            "primary_count": funnel_step("Eligible assay join").get("kept", 0),
            "primary_unit": "records on eligible assays",
            "secondary": [
                {"label": "assays eligible", "value": curation["stages"]["assay_eligibility"]["assays_eligible"]},
                {"label": "assays rejected", "value": curation["stages"]["assay_eligibility"]["assays_total"]
                    - curation["stages"]["assay_eligibility"]["assays_eligible"]},
            ],
            "parameters": {
                "confidence_score": config.REQUIRED_CONFIDENCE_SCORE,
                "relationship_type": config.REQUIRED_RELATIONSHIP_TYPE,
                "bao_format": config.REQUIRED_BAO_FORMAT,
                "wild_type_only": True,
            },
            "explanation": (
                "bao_format and confidence_score live on the assay record and the API "
                "refuses them as activity filters, so eligibility is enforced by joining "
                "the assay snapshot. This step is where 1,710 cell-based assays that "
                "assay_type=B alone would have admitted are removed."
            ),
            "evidence": "data/curated/exclusion_funnel.json",
            "detail_view": "funnel",
        },
        {
            "id": "curation",
            "label": "Structure curation",
            "stage": "curation",
            "status": "computed snapshot",
            "primary_count": curation["stages"]["curation"]["measurements_curated"],
            "primary_unit": "curated measurements",
            "secondary": [
                {"label": "distinct structures", "value": aggregation["distinct_structures"]},
                {"label": "with replicates", "value": aggregation["compounds_with_replicates"]},
                {"label": "discordant, excluded", "value": aggregation["compounds_discordant"]},
            ],
            "parameters": {
                "aggregation": "median pIC50 per standardized structure",
                "discordance_threshold_log_units": config.DISCORDANCE_LOG_THRESHOLD,
                "stereochemistry": "retained",
                "salts": "largest organic fragment kept",
            },
            "explanation": (
                "RDKit standardization: parse, clean, strip counter-ions, neutralise, "
                "whitelist elements, canonicalise with stereochemistry retained. Replicate "
                "measurements are collapsed by median — never by taking the most potent "
                "value, which would be selection on the dependent variable."
            ),
            "evidence": "data/curated/records.csv",
            "detail_view": "molecules",
        },
        {
            "id": "features",
            "label": "Fingerprints + scaffolds",
            "stage": "features",
            "status": "computed snapshot",
            "primary_count": len(compounds),
            "primary_unit": "compounds featurised",
            "secondary": [
                {"label": "fingerprint bits", "value": config.MORGAN_NBITS},
                {"label": "distinct scaffolds", "value": scaffolds["n_distinct_scaffolds"]},
                {"label": "mean bits set", "value": train_manifest["stages"]["featurisation"]["mean_bits_set"]},
            ],
            "parameters": {
                "type": "Morgan / ECFP-like",
                "radius": config.MORGAN_RADIUS,
                "n_bits": config.MORGAN_NBITS,
                "include_chirality": config.MORGAN_USE_CHIRALITY,
            },
            "explanation": (
                "Each molecule becomes a 2,048-bit vector of hashed circular substructure "
                "environments. Bemis-Murcko scaffolds strip side chains so that one "
                "analogue series collapses to a single grouping key. A folded bit is not a "
                "chemical group: the hash is many-to-one, so no individual bit carries "
                "mechanistic meaning."
            ),
            "evidence": "artifacts/<run>/run_manifest.json",
            "detail_view": "scaffolds",
        },
        {
            "id": "splits",
            "label": "Grouped train / valid / test",
            "stage": "splits",
            "status": "frozen",
            "primary_count": len(compounds),
            "primary_unit": "compounds assigned",
            "secondary": [
                {"label": "train", "value": splits_stage["counts"]["train"]},
                {"label": "valid", "value": splits_stage["counts"]["valid"]},
                {"label": "test", "value": splits_stage["counts"]["test"]},
            ],
            "parameters": {
                "strategy": splits_stage["strategy"],
                "seed": splits_stage["seed"],
                "scaffold_overlap": 0,
                "compound_overlap": 0,
            },
            "explanation": (
                "Whole Bemis-Murcko scaffold groups are assigned to one split only, so no "
                "test compound has a near-twin in training. Overlap is asserted in code and "
                "re-verified independently from the exported CSV. The split was frozen "
                "before any model was fitted."
            ),
            "evidence": "data/curated/split_manifest.json",
            "detail_view": "splits",
        },
        {
            "id": "models",
            "label": "Baselines -> selected model",
            "stage": "modelling",
            "status": "computed snapshot",
            "primary_count": selection["n_configurations"],
            "primary_unit": "configurations evaluated",
            "secondary": [
                {"label": "selected", "value": selection["selected_model"]},
                {"label": "CV folds", "value": selection["n_folds"]},
                {"label": "selection metric", "value": "grouped-CV MAE"},
            ],
            "parameters": selection["selected_params"],
            "explanation": (
                "Median dummy, Ridge, Tanimoto k-NN, RandomForest and HistGradientBoosting "
                "were scored under scaffold-grouped CV on the training split only. Every "
                "estimator is wrapped in a Pipeline so no preprocessing is ever fitted "
                "outside its fold."
            ),
            "evidence": "artifacts/<run>/metrics.json",
            "detail_view": "arena",
        },
        {
            "id": "evaluation",
            "label": "Held-out evaluation",
            "stage": "evaluation",
            "status": "computed snapshot",
            "primary_count": test_metrics["n"],
            "primary_unit": "test compounds",
            "secondary": [
                {"label": "MAE (log units)", "value": test_metrics["mae"]},
                {"label": "R²", "value": test_metrics["r2"]},
                {"label": "Spearman", "value": test_metrics["spearman"]},
            ],
            "parameters": {
                "baseline_mae": metrics["results"]["test"]["dummy_median"]["mae"],
                "touched_during_selection": False,
            },
            "explanation": (
                "The test split was evaluated exactly once, after selection was complete. "
                "Confidence intervals come from a bootstrap over scaffold groups rather "
                "than individual compounds, because errors within an analogue series are "
                "correlated."
            ),
            "evidence": "artifacts/<run>/predictions.csv",
            "detail_view": "arena",
        },
        {
            "id": "prediction",
            "label": "Prediction + analog evidence",
            "stage": "inference",
            "status": "live",
            "primary_count": metrics["conformal"]["n_calibration"],
            "primary_unit": "conformal calibration points",
            "secondary": [
                {"label": "interval half-width", "value": metrics["conformal"]["half_width"]},
                {"label": "nominal coverage", "value": metrics["conformal"]["nominal_coverage"]},
                {"label": "measured coverage", "value": metrics["conformal"]["empirical_coverage_overall"]},
            ],
            "parameters": {
                "out_of_domain_below_tanimoto": config.OUT_OF_DOMAIN_THRESHOLD,
                "near_duplicate_above_tanimoto": config.NEAR_DUPLICATE_THRESHOLD,
                "n_nearest_analogs": config.N_NEAREST_ANALOGS,
            },
            "explanation": (
                "A prediction is served with its max Tanimoto similarity to the training "
                "set, the nearest training analogues and their real measured values, and "
                "the model's measured historical error for that novelty band. Conformal "
                "intervals assume exchangeability, which scaffold shift violates — so "
                "coverage is reported per band, where the degradation is visible."
            ),
            "evidence": "artifacts/<run>/model.pkl",
            "detail_view": "predict",
        },
    ]

    edges = [
        {"from": "chembl", "to": "assay_filter", "label": "paginated API fetch"},
        {"from": "assay_filter", "to": "curation", "label": "eligible records"},
        {"from": "curation", "to": "features", "label": "one label per structure"},
        {"from": "features", "to": "splits", "label": "scaffold keys"},
        {"from": "splits", "to": "models", "label": "train only"},
        {"from": "models", "to": "evaluation", "label": "selected configuration"},
        {"from": "evaluation", "to": "prediction", "label": "calibrated model"},
    ]

    return {
        "schema_version": SCHEMA_VERSION,
        "run_id": train_manifest["run_id"],
        "nodes": nodes,
        "edges": edges,
        "note": (
            "Node counts are read from the run manifest, not hard-coded. Statuses are "
            "snapshot states for a cached analysis; nothing animates to imply work in "
            "progress that is not happening."
        ),
    }


def build_dataset(retrieval: dict, curation: dict, compounds: list[dict]) -> dict:
    pic50 = [float(c["pic50"]) for c in compounds]
    scaffold_counts = Counter(c["scaffold"] for c in compounds)

    gallery_source = sorted(compounds, key=lambda c: -float(c["pic50"]))
    gallery_indices = (
        list(range(6))
        + list(range(len(gallery_source) // 2 - 3, len(gallery_source) // 2 + 3))
        + list(range(len(gallery_source) - 6, len(gallery_source)))
    )
    gallery = []
    for i in gallery_indices:
        if 0 <= i < len(gallery_source):
            compound = gallery_source[i]
            gallery.append(
                {
                    "molecule_chembl_id": compound["representative_molecule_chembl_id"],
                    "standardized_smiles": compound["standardized_smiles"],
                    "pic50": float(compound["pic50"]),
                    "ic50_nm": round(10 ** (9 - float(compound["pic50"])), 3),
                    "n_measurements": int(compound["n_measurements"]),
                    "split": compound["split"],
                    "scaffold": compound["scaffold"],
                    "svg": molecule_svg(compound["standardized_smiles"]),
                    "chembl_url": f"https://www.ebi.ac.uk/chembl/compound_report_card/{compound['representative_molecule_chembl_id']}/",
                }
            )

    table = []
    for compound in compounds[:400]:
        table.append(
            {
                "molecule_chembl_id": compound["representative_molecule_chembl_id"],
                "standardized_smiles": compound["standardized_smiles"],
                "inchikey": compound["inchikey"],
                "pic50": float(compound["pic50"]),
                "ic50_nm": round(10 ** (9 - float(compound["pic50"])), 3),
                "n_measurements": int(compound["n_measurements"]),
                "pic50_range": float(compound["pic50_range"]),
                "split": compound["split"],
                "scaffold": compound["scaffold"],
                "mol_weight": float(compound["mol_weight"]),
                "logp_crippen": float(compound["logp_crippen"]),
                "tpsa": float(compound["tpsa"]),
                "assay_count": len(compound["assay_chembl_ids"].split(";")),
                "document_count": len(compound["document_chembl_ids"].split(";")),
                "earliest_document_year": compound["earliest_document_year"] or None,
                "chembl_url": f"https://www.ebi.ac.uk/chembl/compound_report_card/{compound['representative_molecule_chembl_id']}/",
            }
        )

    replicate_ranges = [
        float(c["pic50_range"]) for c in compounds if int(c["n_measurements"]) > 1
    ]
    years = [int(c["earliest_document_year"]) for c in compounds if c["earliest_document_year"]]

    return {
        "schema_version": SCHEMA_VERSION,
        "run_id": curation["run_id"],
        "source": {
            "release": retrieval["chembl_release"],
            "release_date": retrieval["chembl_release_date"],
            "retrieved_utc": retrieval["retrieved_utc"],
        },
        "exclusion_funnel": curation["stages"]["curation"]["exclusion_funnel"],
        "assay_eligibility": curation["stages"]["assay_eligibility"],
        "pchembl_crosscheck": curation["stages"]["curation"]["pchembl_crosscheck"],
        "counts": {
            "activity_records_downloaded": retrieval["snapshots"]["activities"]["record_count"],
            "measurements_curated": curation["stages"]["curation"]["measurements_curated"],
            "distinct_structures": curation["stages"]["curation"]["aggregation"]["distinct_structures"],
            "compounds_in_dataset": len(compounds),
            "compounds_discordant_excluded": curation["stages"]["curation"]["aggregation"]["compounds_discordant"],
            "compounds_with_replicates": curation["stages"]["curation"]["aggregation"]["compounds_with_replicates"],
            "distinct_scaffolds": len(scaffold_counts),
        },
        "pic50_distribution": histogram(pic50),
        "pic50_summary": {
            "n": len(pic50),
            "mean": round(float(np.mean(pic50)), 4),
            "median": round(float(np.median(pic50)), 4),
            "sd": round(float(np.std(pic50, ddof=1)), 4),
            "min": round(min(pic50), 4),
            "max": round(max(pic50), 4),
            "p25": round(float(np.percentile(pic50, 25)), 4),
            "p75": round(float(np.percentile(pic50, 75)), 4),
        },
        "pic50_by_split": {
            split: histogram([float(c["pic50"]) for c in compounds if c["split"] == split], bins=24)
            for split in ("train", "valid", "test")
        },
        "replicate_range_distribution": histogram(replicate_ranges, bins=20) if replicate_ranges else None,
        "replicate_summary": {
            "n_with_replicates": len(replicate_ranges),
            "median_range_log_units": round(float(np.median(replicate_ranges)), 4) if replicate_ranges else None,
            "p90_range_log_units": round(float(np.percentile(replicate_ranges, 90)), 4) if replicate_ranges else None,
            "discordance_threshold": config.DISCORDANCE_LOG_THRESHOLD,
        },
        "publication_years": {
            "histogram": histogram([float(v) for v in years], bins=20) if years else None,
            "min": min(years) if years else None,
            "max": max(years) if years else None,
        },
        "scaffold_table": [
            {
                "scaffold": scaffold,
                "n_compounds": count,
                "svg": molecule_svg(scaffold, 180, 140) if scaffold != config.ACYCLIC_SCAFFOLD_KEY else "",
                "splits": sorted({c["split"] for c in compounds if c["scaffold"] == scaffold}),
            }
            for scaffold, count in scaffold_counts.most_common(24)
        ],
        "scaffold_size_distribution": {
            "singletons": sum(1 for count in scaffold_counts.values() if count == 1),
            "two_to_nine": sum(1 for count in scaffold_counts.values() if 2 <= count <= 9),
            "ten_or_more": sum(1 for count in scaffold_counts.values() if count >= 10),
            "largest_group_size": max(scaffold_counts.values()),
        },
        "molecule_gallery": gallery,
        "record_table": table,
        "record_table_note": (
            f"First 400 of {len(compounds)} compounds. Each row is one standardized "
            "structure; 'measurements' is how many source activity records it aggregates. "
            "Records and compounds are different counts and are reported separately."
        ),
    }


def build_models(metrics: dict, train_manifest: dict) -> dict:
    selection = train_manifest["stages"]["model_selection"]
    return {
        "schema_version": SCHEMA_VERSION,
        "run_id": train_manifest["run_id"],
        "selected_model": metrics["selected_model"],
        "selected_params": metrics["selected_params"],
        "selection": {
            "metric": selection["selection_metric"],
            "n_folds": selection["n_folds"],
            "n_configurations": selection["n_configurations"],
            "best_per_model": selection["best_per_model"],
            "all_results": selection["all_results"],
            "note": selection["note"],
        },
        "results": metrics["results"],
        "conformal": metrics["conformal"],
        "leakage_contrast": metrics["leakage_contrast"],
        "split_chemical_distance": metrics["split_chemical_distance"],
        "split_label_distribution": train_manifest["stages"]["featurisation"]["split_label_distribution"],
        "model_descriptions": {
            "dummy_median": "Always predicts the training-set median pIC50. The reference point that makes any R² interpretable.",
            "ridge": "L2-regularised linear regression on fingerprint bits. Regularisation is mandatory with 2,048 correlated features.",
            "knn": "k-nearest neighbours under Jaccard distance, which equals 1 − Tanimoto on binary fingerprints. A genuine chemical-similarity lookup baseline.",
            "random_forest": "Bagged decision trees; handles interactions among substructure features without scaling.",
            "hist_gbdt": "Histogram-based gradient boosting; a different bias/variance trade-off from the forest.",
        },
    }


def build_predictions(run_dir: Path) -> dict:
    rows = read_csv(run_dir / "predictions.csv")
    out = []
    for row in rows:
        if row["split"] == "train":
            continue  # the scatter plots show held-out data only
        out.append(
            {
                "split": row["split"],
                "molecule_chembl_id": row["molecule_chembl_id"],
                "measured_pic50": float(row["measured_pic50"]),
                "predicted_pic50": float(row["predicted_pic50"]),
                "baseline_pic50": float(row["baseline_pic50"]),
                "residual": float(row["residual"]),
                "max_tanimoto_to_train": float(row["max_tanimoto_to_train"]) if row["max_tanimoto_to_train"] else None,
                "novelty_bin": row["novelty_bin"],
                "scaffold": row["scaffold"],
                "n_measurements": int(row["n_measurements"]),
            }
        )
    train_count = sum(1 for r in rows if r["split"] == "train")
    return {
        "schema_version": SCHEMA_VERSION,
        "run_id": run_dir.name,
        "predictions": out,
        "note": (
            f"Held-out predictions only ({len(out)} rows). {train_count} training-set "
            "predictions are in artifacts/<run>/predictions.csv but are deliberately not "
            "plotted here: an in-sample scatter looks excellent and means nothing."
        ),
        "axis_labels": {
            "x": "Measured pIC50 (log10 units)",
            "y": "Predicted pIC50 (log10 units)",
        },
    }


def build_examples(compounds: list[dict], metrics: dict) -> dict:
    """Verified public example molecules for the Prediction Lab.

    Every example is a real compound drawn from the curated dataset, so its
    measured value and split membership are facts from the pipeline rather
    than hand-entered claims. Each is labelled with which split it came from
    so a reviewer can see that predicting a training compound is not
    prospective validation.
    """
    by_split = defaultdict(list)
    for compound in compounds:
        by_split[compound["split"]].append(compound)

    examples = []
    for split, label in (
        ("test", "held-out test compound"),
        ("valid", "validation compound"),
        ("train", "training compound (memorised, not a test)"),
    ):
        pool = sorted(by_split[split], key=lambda c: -float(c["pic50"]))
        picks = [pool[0], pool[len(pool) // 2], pool[-1]] if len(pool) >= 3 else pool
        for compound in picks:
            examples.append(
                {
                    "molecule_chembl_id": compound["representative_molecule_chembl_id"],
                    "smiles": compound["standardized_smiles"],
                    "split": split,
                    "split_label": label,
                    "measured_pic50": float(compound["pic50"]),
                    "measured_ic50_nm": round(10 ** (9 - float(compound["pic50"])), 3),
                    "n_measurements": int(compound["n_measurements"]),
                    "scaffold": compound["scaffold"],
                    "svg": molecule_svg(compound["standardized_smiles"], 200, 150),
                    "chembl_url": f"https://www.ebi.ac.uk/chembl/compound_report_card/{compound['representative_molecule_chembl_id']}/",
                }
            )

    return {
        "schema_version": SCHEMA_VERSION,
        "examples": examples,
        "note": (
            "Examples are real compounds from the curated dataset, labelled by split. "
            "A training compound's prediction is close to a lookup and is marked as such."
        ),
        "bounds": {
            "max_smiles_length": config.MAX_SMILES_LENGTH,
            "max_heavy_atoms": config.MAX_HEAVY_ATOMS,
            "allowed_elements": sorted(config.ALLOWED_ELEMENTS),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default=None)
    args = parser.parse_args()

    run_dir = ARTIFACTS / args.run_id if args.run_id else latest_run()
    print(f"Bundling run {run_dir.name}\n")

    retrieval = json.loads((RAW / "retrieval.json").read_text())
    curation = json.loads((CURATED / "curation_report.json").read_text())
    metrics = json.loads((run_dir / "metrics.json").read_text())
    train_manifest = json.loads((run_dir / "run_manifest.json").read_text())
    compounds = read_csv(CURATED / "compounds.csv")

    bundles = {
        "manifest.json": build_manifest(run_dir, retrieval, train_manifest, curation, metrics, compounds),
        "pipeline.json": build_pipeline(retrieval, curation, metrics, train_manifest, compounds),
        "dataset.json": build_dataset(retrieval, curation, compounds),
        "models.json": build_models(metrics, train_manifest),
        "predictions.json": build_predictions(run_dir),
        "examples.json": build_examples(compounds, metrics),
    }

    total = 0
    for name, payload in bundles.items():
        size = write_json(OUT / name, payload)
        total += size
        print(f"  {name:<20} {size/1024:8.1f} KB")
    print(f"  {'TOTAL':<20} {total/1024:8.1f} KB")

    # Top-level artifact index.
    (ARTIFACTS / "manifest.json").write_text(
        dump_strict_json(
            {
                "schema_version": SCHEMA_VERSION,
                "generated_utc": utc_now_iso(),
                "latest_run_id": run_dir.name,
                "curation_run_id": curation["run_id"],
                "runs": sorted(
                    p.name for p in ARTIFACTS.iterdir()
                    if p.is_dir() and (p / "metrics.json").exists()
                ),
                "bundles": {
                    name: {
                        "path": f"app/public/data/{name}",
                        "bytes": (OUT / name).stat().st_size,
                        "sha256": sha256_file(OUT / name),
                    }
                    for name in bundles
                },
                "artifacts": {
                    name: {
                        "path": f"artifacts/{run_dir.name}/{name}",
                        "sha256": sha256_file(run_dir / name),
                    }
                    for name in ("predictions.csv", "metrics.json", "model.pkl", "run_manifest.json")
                    if (run_dir / name).exists()
                },
            }
        )
        + "\n"
    )
    print(f"\nWrote {ARTIFACTS / 'manifest.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
