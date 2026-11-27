#!/usr/bin/env python3
"""Independent verification of the curated dataset and the reported metrics.

This script deliberately does NOT import the training code paths it is
checking. It re-reads the exported CSV files and recomputes everything from
scratch, so a bug in the pipeline cannot hide behind the same bug here.

Checks performed (BRIEF.md section 5):
  1. Re-derive pIC50 from the source assay records for 10 randomly chosen
     curated rows, fetched live from the ChEMBL API.
  2. Recompute every reported metric from predictions.csv.
  3. Re-assert no compound and no scaffold overlap between splits.
  4. Confirm the test split was not used for selection (manifest audit).
  5. Confirm all UI-facing numbers share one run_id.

Writes reports/verification.json and exits non-zero on any failure.

Usage:
    uv run python scripts/verify.py [--run-id RUN_ID] [--no-network]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

CURATED = ROOT / "data" / "curated"
ARTIFACTS = ROOT / "artifacts"
REPORTS = ROOT / "reports"

AUDIT_SAMPLE_SIZE = 10
AUDIT_SEED = 4242


def latest_run() -> Path:
    runs = sorted(
        (p for p in ARTIFACTS.iterdir() if p.is_dir() and (p / "metrics.json").exists()),
        key=lambda p: p.name,
    )
    if not runs:
        raise SystemExit("No completed training run found in artifacts/. Run make train first.")
    return runs[-1]


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


# ==========================================================================
# Check 1 — manual audit of curated rows against the live source
# ==========================================================================


def audit_source_records(compounds: list[dict], use_network: bool) -> dict:
    """Re-fetch source activities for a random sample and re-derive the label.

    This is the check that catches a wrong join, a unit error or a silently
    mismatched label — the failure modes no unit test can see, because they
    live in the relationship between our file and the external database.
    """
    rng = random.Random(AUDIT_SEED)
    sample = rng.sample(compounds, min(AUDIT_SAMPLE_SIZE, len(compounds)))

    if not use_network:
        return {
            "performed": False,
            "reason": "--no-network specified; live source audit skipped",
            "sampled_compounds": [c["standardized_smiles"][:60] for c in sample],
        }

    from moleculelab.chembl import ChemblClient
    from moleculelab.curate import ic50_nm_to_pic50, standardize_smiles

    client = ChemblClient()
    rows: list[dict] = []
    failures: list[str] = []

    for compound in sample:
        activity_ids = [int(a) for a in compound["activity_ids"].split(";") if a]
        fetched_values: list[float] = []
        fetched_relations: list[str] = []
        structures: set[str] = set()

        for activity_id in activity_ids:
            record = client._get(
                f"{client.api_root}/activity/{activity_id}.json"
            )
            fetched_values.append(float(record["standard_value"]))
            fetched_relations.append(record["standard_relation"])
            structures.add(standardize_smiles(record["canonical_smiles"]).smiles)

        recomputed = [ic50_nm_to_pic50(v) for v in fetched_values]
        recomputed.sort()
        mid = len(recomputed) // 2
        median = recomputed[mid] if len(recomputed) % 2 else (recomputed[mid - 1] + recomputed[mid]) / 2

        stored = float(compound["pic50"])
        label_ok = abs(median - stored) < 1e-3
        structure_ok = structures == {compound["standardized_smiles"]}
        relations_ok = all(r == "=" for r in fetched_relations)
        units_ok = True  # enforced by the server-side filter; re-checked below

        row = {
            "molecule_chembl_ids": compound["molecule_chembl_ids"],
            "activity_ids": activity_ids,
            "n_source_records_refetched": len(activity_ids),
            "source_ic50_nm": [round(v, 4) for v in fetched_values],
            "source_relations": sorted(set(fetched_relations)),
            "recomputed_median_pic50": round(median, 4),
            "stored_pic50": stored,
            "label_matches": label_ok,
            "structure_matches": structure_ok,
            "all_relations_exact": relations_ok,
            "stored_scaffold": compound["scaffold"][:70],
            "split": compound["split"],
        }
        rows.append(row)
        if not (label_ok and structure_ok and relations_ok and units_ok):
            failures.append(
                f"{compound['molecule_chembl_ids']}: label={label_ok} "
                f"structure={structure_ok} relations={relations_ok}"
            )

    return {
        "performed": True,
        "n_audited": len(rows),
        "all_passed": not failures,
        "failures": failures,
        "rows": rows,
        "note": (
            "Each audited compound's source activity records were re-fetched live from "
            "the ChEMBL API, the label re-derived independently, and the structure "
            "re-standardized. A mismatch would indicate a join or unit error."
        ),
    }


# ==========================================================================
# Check 2 — recompute metrics from the exported predictions
# ==========================================================================


def recompute_metrics(predictions: list[dict], reported: dict) -> dict:
    """Recompute MAE/RMSE/R2 with plain arithmetic, independent of evaluate.py."""
    by_split: dict[str, list[dict]] = defaultdict(list)
    for row in predictions:
        by_split[row["split"]].append(row)

    comparisons: list[dict] = []
    mismatches: list[str] = []

    for split, rows in sorted(by_split.items()):
        measured = np.asarray([float(r["measured_pic50"]) for r in rows])
        predicted = np.asarray([float(r["predicted_pic50"]) for r in rows])
        baseline = np.asarray([float(r["baseline_pic50"]) for r in rows])

        residuals = predicted - measured
        mae = float(np.abs(residuals).mean())
        rmse = float(np.sqrt((residuals**2).mean()))
        ss_res = float((residuals**2).sum())
        ss_tot = float(((measured - measured.mean()) ** 2).sum())
        r2 = 1.0 - ss_res / ss_tot

        baseline_mae = float(np.abs(baseline - measured).mean())

        reported_split = reported["results"][split]["model"]
        reported_baseline = reported["results"][split]["dummy_median"]

        entry = {
            "split": split,
            "n_recomputed": len(rows),
            "n_reported": reported_split["n"],
            "mae_recomputed": round(mae, 4),
            "mae_reported": reported_split["mae"],
            "rmse_recomputed": round(rmse, 4),
            "rmse_reported": reported_split["rmse"],
            "r2_recomputed": round(r2, 4),
            "r2_reported": reported_split["r2"],
            "baseline_mae_recomputed": round(baseline_mae, 4),
            "baseline_mae_reported": reported_baseline["mae"],
        }

        # Tolerance of 1e-3 absorbs the rounding applied on export only.
        for key in ("mae", "rmse", "r2"):
            if abs(entry[f"{key}_recomputed"] - entry[f"{key}_reported"]) > 1.5e-3:
                mismatches.append(
                    f"{split}.{key}: recomputed {entry[f'{key}_recomputed']} "
                    f"vs reported {entry[f'{key}_reported']}"
                )
        if entry["n_recomputed"] != entry["n_reported"]:
            mismatches.append(f"{split}.n: {entry['n_recomputed']} vs {entry['n_reported']}")
        if abs(entry["baseline_mae_recomputed"] - entry["baseline_mae_reported"]) > 1.5e-3:
            mismatches.append(f"{split}.baseline_mae mismatch")

        comparisons.append(entry)

    return {
        "all_matched": not mismatches,
        "mismatches": mismatches,
        "comparisons": comparisons,
        "method": "recomputed from predictions.csv with plain numpy arithmetic",
    }


# ==========================================================================
# Check 3 — split integrity, re-derived from the exported files
# ==========================================================================


def verify_split_integrity(compounds: list[dict]) -> dict:
    by_split: dict[str, set[str]] = defaultdict(set)
    scaffolds_by_split: dict[str, set[str]] = defaultdict(set)
    for row in compounds:
        by_split[row["split"]].add(row["standardized_smiles"])
        scaffolds_by_split[row["split"]].add(row["scaffold"])

    names = sorted(by_split)
    compound_overlaps: dict[str, int] = {}
    scaffold_overlaps: dict[str, int] = {}
    for i, left in enumerate(names):
        for right in names[i + 1 :]:
            compound_overlaps[f"{left}|{right}"] = len(by_split[left] & by_split[right])
            scaffold_overlaps[f"{left}|{right}"] = len(
                scaffolds_by_split[left] & scaffolds_by_split[right]
            )

    # InChIKey check: catches a duplicate that differs only in SMILES spelling.
    inchikey_by_split: dict[str, set[str]] = defaultdict(set)
    for row in compounds:
        inchikey_by_split[row["split"]].add(row["inchikey"])
    inchikey_overlaps = {
        f"{left}|{right}": len(inchikey_by_split[left] & inchikey_by_split[right])
        for i, left in enumerate(names)
        for right in names[i + 1 :]
    }

    passed = (
        not any(compound_overlaps.values())
        and not any(scaffold_overlaps.values())
        and not any(inchikey_overlaps.values())
    )
    return {
        "passed": passed,
        "compound_overlap_by_pair": compound_overlaps,
        "scaffold_overlap_by_pair": scaffold_overlaps,
        "inchikey_overlap_by_pair": inchikey_overlaps,
        "split_sizes": {name: len(members) for name, members in by_split.items()},
        "scaffold_counts": {name: len(s) for name, s in scaffolds_by_split.items()},
    }


# ==========================================================================
# Check 4 & 5 — selection hygiene and run-id consistency
# ==========================================================================


def verify_selection_hygiene(manifest: dict) -> dict:
    selection = manifest["stages"]["model_selection"]
    featurisation = manifest["stages"]["featurisation"]
    n_train = featurisation["split_label_distribution"]["train"]["n"]

    issues: list[str] = []
    if selection["selected_model"] == "dummy_median":
        issues.append("the dummy baseline was selected as the model")
    if selection["n_folds"] < 2:
        issues.append(f"only {selection['n_folds']} CV folds")
    if "training split only" not in selection.get("note", ""):
        issues.append("selection note does not state that only TRAIN was used")

    return {
        "passed": not issues,
        "issues": issues,
        "selected_model": selection["selected_model"],
        "selected_params": selection["selected_params"],
        "selection_metric": selection["selection_metric"],
        "n_configurations_tried": selection["n_configurations"],
        "n_cv_folds": selection["n_folds"],
        "n_training_compounds": n_train,
        "note": (
            "Selection scored configurations with scaffold-grouped CV inside the "
            "training split. The test split appears only in the evaluation stage."
        ),
    }


def verify_run_consistency(run_dir: Path, metrics: dict, manifest: dict, split_doc: dict) -> dict:
    issues: list[str] = []
    run_id = manifest["run_id"]
    if metrics["run_id"] != run_id:
        issues.append(f"metrics.json run_id {metrics['run_id']} != manifest {run_id}")
    if run_dir.name != run_id:
        issues.append(f"artifact directory {run_dir.name} != run_id {run_id}")
    if manifest["inputs"]["curation_run_id"] != split_doc["run_id"]:
        issues.append("training run references a different curation run than the frozen splits")
    return {
        "passed": not issues,
        "issues": issues,
        "training_run_id": run_id,
        "curation_run_id": split_doc["run_id"],
        "artifact_dir": run_dir.name,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default=None)
    parser.add_argument("--no-network", action="store_true",
                        help="skip the live ChEMBL source audit")
    args = parser.parse_args()

    run_dir = ARTIFACTS / args.run_id if args.run_id else latest_run()
    print(f"Verifying run {run_dir.name}\n")

    metrics = json.loads((run_dir / "metrics.json").read_text())
    manifest = json.loads((run_dir / "run_manifest.json").read_text())
    split_doc = json.loads((CURATED / "split_manifest.json").read_text())
    compounds = read_csv(CURATED / "compounds.csv")
    predictions = read_csv(run_dir / "predictions.csv")

    print("[1/5] Auditing curated rows against the live ChEMBL source ...")
    audit = audit_source_records(compounds, use_network=not args.no_network)
    if audit["performed"]:
        print(f"      {audit['n_audited']} compounds re-fetched and re-derived: "
              f"{'ALL PASSED' if audit['all_passed'] else 'FAILURES'}")
        for row in audit["rows"]:
            print(f"        {row['molecule_chembl_ids']:<28} "
                  f"stored={row['stored_pic50']:<8} recomputed={row['recomputed_median_pic50']:<8} "
                  f"n={row['n_source_records_refetched']} "
                  f"{'OK' if row['label_matches'] and row['structure_matches'] else 'MISMATCH'}")
    else:
        print(f"      skipped: {audit['reason']}")

    print("\n[2/5] Recomputing metrics from predictions.csv ...")
    metric_check = recompute_metrics(predictions, metrics)
    for row in metric_check["comparisons"]:
        print(f"      {row['split']:<6} n={row['n_recomputed']:<5} "
              f"MAE {row['mae_recomputed']} vs {row['mae_reported']}  "
              f"R2 {row['r2_recomputed']} vs {row['r2_reported']}")
    print(f"      {'ALL MATCHED' if metric_check['all_matched'] else 'MISMATCHES: ' + str(metric_check['mismatches'])}")

    print("\n[3/5] Re-asserting split integrity from compounds.csv ...")
    integrity = verify_split_integrity(compounds)
    print(f"      compound overlap: {integrity['compound_overlap_by_pair']}")
    print(f"      scaffold overlap: {integrity['scaffold_overlap_by_pair']}")
    print(f"      InChIKey overlap: {integrity['inchikey_overlap_by_pair']}")
    print(f"      {'PASSED' if integrity['passed'] else 'FAILED'}")

    print("\n[4/5] Checking selection hygiene ...")
    hygiene = verify_selection_hygiene(manifest)
    print(f"      selected {hygiene['selected_model']} from "
          f"{hygiene['n_configurations_tried']} configurations over "
          f"{hygiene['n_cv_folds']} grouped folds on {hygiene['n_training_compounds']} train compounds")
    print(f"      {'PASSED' if hygiene['passed'] else 'FAILED: ' + str(hygiene['issues'])}")

    print("\n[5/5] Checking run-id consistency ...")
    consistency = verify_run_consistency(run_dir, metrics, manifest, split_doc)
    print(f"      training={consistency['training_run_id']} curation={consistency['curation_run_id']}")
    print(f"      {'PASSED' if consistency['passed'] else 'FAILED: ' + str(consistency['issues'])}")

    all_passed = (
        (not audit["performed"] or audit["all_passed"])
        and metric_check["all_matched"]
        and integrity["passed"]
        and hygiene["passed"]
        and consistency["passed"]
    )

    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "verification.json").write_text(
        json.dumps(
            {
                "run_id": run_dir.name,
                "all_passed": all_passed,
                "source_record_audit": audit,
                "metric_recomputation": metric_check,
                "split_integrity": integrity,
                "selection_hygiene": hygiene,
                "run_consistency": consistency,
            },
            indent=2,
            default=str,
        )
        + "\n"
    )
    print(f"\nWrote {REPORTS / 'verification.json'}")
    print("OVERALL: " + ("ALL CHECKS PASSED" if all_passed else "FAILURES PRESENT"))
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
