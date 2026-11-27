#!/usr/bin/env python3
"""Train, select and evaluate models on the frozen splits.

Order of operations is deliberate and enforced:
  1. load the FROZEN split manifest (never regenerated here)
  2. featurise
  3. grouped-CV model selection on TRAIN only
  4. calibrate conformal intervals on VALID
  5. evaluate once on TEST
  6. export predictions, metrics, model artifact, model card

Writes to artifacts/<run_id>/ and updates artifacts/manifest.json.

Usage:
    uv run python scripts/train.py
"""

from __future__ import annotations

import csv
import json
import pickle
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from moleculelab import applicability, config, evaluate, features, models, splits  # noqa: E402
from moleculelab.provenance import dump_strict_json, new_run_manifest, sha256_file  # noqa: E402

CURATED = ROOT / "data" / "curated"
ARTIFACTS = ROOT / "artifacts"


def load_compounds() -> list[dict]:
    with open(CURATED / "compounds.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        row["pic50"] = float(row["pic50"])
        row["n_measurements"] = int(row["n_measurements"])
        row["pic50_range"] = float(row["pic50_range"])
    return rows


def main() -> int:
    print("Loading frozen splits and curated compounds ...")
    split_doc = json.loads((CURATED / "split_manifest.json").read_text())
    scaffold_split = split_doc["scaffold_split"]
    assignment = scaffold_split["assignment"]
    scaffold_of = scaffold_split["scaffold_of"]
    random_assignment = split_doc["random_split_for_contrast"]["assignment"]

    rows = load_compounds()
    print(f"  {len(rows)} compounds, splits frozen in run {split_doc['run_id']}")

    manifest = new_run_manifest()
    manifest.inputs = {
        "curation_run_id": split_doc["run_id"],
        "split_manifest_sha256": sha256_file(CURATED / "split_manifest.json"),
        "compounds_sha256": sha256_file(CURATED / "compounds.csv"),
        "n_compounds": len(rows),
    }
    print(f"  training run ID: {manifest.run_id}\n")

    # -- featurise ---------------------------------------------------------
    print("Featurising (Morgan r=%d, %d bits, chirality=%s) ..."
          % (config.MORGAN_RADIUS, config.MORGAN_NBITS, config.MORGAN_USE_CHIRALITY))
    smiles = [r["standardized_smiles"] for r in rows]
    X = features.featurize_smiles(smiles)
    y = np.asarray([r["pic50"] for r in rows], dtype=np.float64)
    print(f"  feature matrix {X.shape}, mean bits set = {X.sum(axis=1).mean():.1f}")

    idx = {name: np.asarray([i for i, s in enumerate(smiles) if assignment[s] == name],
                            dtype=np.int64)
           for name in ("train", "valid", "test")}
    for name, indices in idx.items():
        print(f"  {name:<6} n={indices.size:>5} pIC50 mean={y[indices].mean():.2f} "
              f"sd={y[indices].std(ddof=1):.2f} range=[{y[indices].min():.2f}, {y[indices].max():.2f}]")

    manifest.record_stage(
        "featurisation",
        feature_spec=features.fingerprint_spec(),
        matrix_shape=list(X.shape),
        mean_bits_set=round(float(X.sum(axis=1).mean()), 2),
        split_label_distribution={
            name: {
                "n": int(indices.size),
                "pic50_mean": round(float(y[indices].mean()), 4),
                "pic50_sd": round(float(y[indices].std(ddof=1)), 4),
                "pic50_min": round(float(y[indices].min()), 4),
                "pic50_max": round(float(y[indices].max()), 4),
            }
            for name, indices in idx.items()
        },
    )

    # -- chemical distance between splits ---------------------------------
    print("\nMeasuring chemical distance between splits ...")
    fps = [features.morgan_fingerprint(features.mol_from_smiles(s)) for s in smiles]
    train_fps = [fps[i] for i in idx["train"]]
    distance_profiles = {}
    for name in ("valid", "test"):
        profile = splits.similarity_distribution_across_splits(
            train_fps, [fps[i] for i in idx[name]]
        )
        distance_profiles[name] = profile
        print(f"  {name}: median max-Tanimoto to train = {profile['median_max_tanimoto']}, "
              f"{100*profile['fraction_below_0.40']:.1f}% below 0.40")
    manifest.record_stage("split_chemical_distance", profiles=distance_profiles)

    # -- grouped CV selection on TRAIN only -------------------------------
    print(f"\nModel selection: {config.CV_FOLDS}-fold scaffold-grouped CV on TRAIN only")
    train_smiles = [smiles[i] for i in idx["train"]]
    folds = splits.grouped_cv_folds(train_smiles, scaffold_of, n_folds=config.CV_FOLDS)
    print(f"  fold sizes: {[len(t) for _, t in folds]}")
    X_train, y_train = X[idx["train"]], y[idx["train"]]

    selection = models.select_model(X_train, y_train, folds)
    print(f"\n  SELECTED: {selection.selected_model} {selection.selected_params}")
    manifest.record_stage("model_selection", **selection.to_dict())

    # -- fit final on TRAIN, calibrate on VALID ---------------------------
    print("\nFitting selected model on TRAIN ...")
    model = models.fit_final(selection.selected_model, selection.selected_params, X_train, y_train)

    dummy = models.fit_final("dummy_median", {}, X_train, y_train)

    predictions: dict[str, dict] = {}
    for name in ("train", "valid", "test"):
        indices = idx[name]
        predictions[name] = {
            "model": model.predict(X[indices]),
            "dummy": dummy.predict(X[indices]),
            "y_true": y[indices],
            "indices": indices,
        }

    print("\nCalibrating split-conformal intervals on VALID ...")
    conformal = applicability.calibrate_conformal(
        predictions["valid"]["y_true"], predictions["valid"]["model"]
    )
    print(f"  half-width = {conformal.half_width} log units "
          f"(nominal {100*conformal.nominal_coverage:.0f}% coverage, n={conformal.n_calibration})")

    # -- novelty per held-out compound ------------------------------------
    novelty: dict[str, np.ndarray] = {}
    for name in ("valid", "test"):
        novelty[name] = np.asarray(
            [features.bulk_tanimoto(fps[i], train_fps).max() for i in idx[name]],
            dtype=np.float64,
        )

    # -- evaluate ---------------------------------------------------------
    print("\n" + "=" * 72)
    print("EVALUATION")
    print("=" * 72)

    results: dict[str, dict] = {}
    for name in ("train", "valid", "test"):
        pack = predictions[name]
        model_metrics = evaluate.regression_metrics(pack["y_true"], pack["model"])
        dummy_metrics = evaluate.regression_metrics(pack["y_true"], pack["dummy"])
        entry = {
            "model": model_metrics.to_dict(),
            "dummy_median": dummy_metrics.to_dict(),
            "vs_baseline": evaluate.compare_to_baseline(model_metrics, dummy_metrics),
            "residuals": evaluate.residual_summary(pack["y_true"], pack["model"]),
        }
        if name in novelty:
            entry["errors_by_novelty"] = evaluate.errors_by_novelty_bin(
                pack["y_true"], pack["model"], novelty[name]
            )
            groups = [scaffold_of[smiles[i]] for i in pack["indices"]]
            entry["bootstrap"] = evaluate.bootstrap_group_intervals(
                pack["y_true"], pack["model"], groups
            )
        results[name] = entry

        print(f"\n{name.upper()}  (n={model_metrics.n})")
        print(f"  model  MAE={model_metrics.mae:.4f}  RMSE={model_metrics.rmse:.4f}  "
              f"R2={model_metrics.r2:.4f}  Spearman={model_metrics.spearman:.4f}")
        print(f"  dummy  MAE={dummy_metrics.mae:.4f}  RMSE={dummy_metrics.rmse:.4f}  "
              f"R2={dummy_metrics.r2:.4f}")
        if name in novelty:
            boot = entry["bootstrap"]
            if boot.get("available"):
                print(f"  scaffold-group bootstrap 95% CI: MAE "
                      f"[{boot['mae']['low']}, {boot['mae']['high']}], "
                      f"R2 [{boot['r2']['low']}, {boot['r2']['high']}]")

    # -- conformal coverage on TEST ---------------------------------------
    conformal = applicability.evaluate_conformal_coverage(
        conformal,
        predictions["test"]["y_true"],
        predictions["test"]["model"],
        novelty["test"],
    )
    print(f"\nConformal coverage on TEST: {100*conformal.empirical_coverage_overall:.1f}% "
          f"(nominal {100*conformal.nominal_coverage:.0f}%)")
    for row in conformal.coverage_by_bin:
        if "empirical_coverage" in row:
            print(f"  {row['label']:<16} n={row['n']:>4}  coverage={100*row['empirical_coverage']:.1f}%")

    print("\nTest error by novelty band:")
    for row in results["test"]["errors_by_novelty"]:
        if "mae" in row:
            print(f"  {row['label']:<16} n={row['n']:>4}  MAE={row['mae']:.3f}  bias={row['bias']:+.3f}")
        else:
            print(f"  {row['label']:<16} n={row['n']:>4}  {row.get('note','')}")

    # -- random-split contrast (D7) ---------------------------------------
    print("\n" + "-" * 72)
    print("LEAKAGE CONTRAST: identical model family on a RANDOM split")
    print("-" * 72)
    rand_idx = {name: np.asarray([i for i, s in enumerate(smiles)
                                  if random_assignment[s] == name], dtype=np.int64)
                for name in ("train", "valid", "test")}
    rand_model = models.fit_final(
        selection.selected_model, selection.selected_params,
        X[rand_idx["train"]], y[rand_idx["train"]]
    )
    rand_pred = rand_model.predict(X[rand_idx["test"]])
    rand_metrics = evaluate.regression_metrics(y[rand_idx["test"]], rand_pred)
    scaffold_test = evaluate.regression_metrics(
        predictions["test"]["y_true"], predictions["test"]["model"]
    )
    print(f"  random-split   test MAE={rand_metrics.mae:.4f}  R2={rand_metrics.r2:.4f}  n={rand_metrics.n}")
    print(f"  scaffold-split test MAE={scaffold_test.mae:.4f}  R2={scaffold_test.r2:.4f}  n={scaffold_test.n}")
    print(f"  => optimism from random splitting: "
          f"{rand_metrics.r2 - scaffold_test.r2:+.4f} R2, "
          f"{scaffold_test.mae - rand_metrics.mae:+.4f} log units MAE")

    leakage_contrast = {
        "random_split_test": rand_metrics.to_dict(),
        "scaffold_split_test": scaffold_test.to_dict(),
        "r2_optimism": round(rand_metrics.r2 - scaffold_test.r2, 4),
        "mae_optimism_log_units": round(scaffold_test.mae - rand_metrics.mae, 4),
        "interpretation": (
            "The random split reports better performance for the same model family and "
            "features. The gap is not model quality: it is the benefit of having "
            "near-identical analogues of each test compound in the training set. Only the "
            "scaffold-split number estimates performance on genuinely new chemistry."
        ),
    }

    manifest.record_stage(
        "evaluation",
        results=results,
        conformal=conformal.to_dict(),
        leakage_contrast=leakage_contrast,
    )

    # -- export ------------------------------------------------------------
    out_dir = ARTIFACTS / manifest.run_id
    out_dir.mkdir(parents=True, exist_ok=True)

    pred_rows = []
    for name in ("train", "valid", "test"):
        pack = predictions[name]
        for position, row_index in enumerate(pack["indices"]):
            row = rows[row_index]
            pred_rows.append(
                {
                    "split": name,
                    "standardized_smiles": row["standardized_smiles"],
                    "molecule_chembl_id": row["representative_molecule_chembl_id"],
                    "scaffold": row["scaffold"],
                    "measured_pic50": round(float(pack["y_true"][position]), 4),
                    "predicted_pic50": round(float(pack["model"][position]), 4),
                    "baseline_pic50": round(float(pack["dummy"][position]), 4),
                    "residual": round(float(pack["model"][position] - pack["y_true"][position]), 4),
                    "max_tanimoto_to_train": round(float(novelty[name][position]), 4)
                    if name in novelty else None,
                    "novelty_bin": applicability.novelty_bin_label(float(novelty[name][position]))
                    if name in novelty else None,
                    "n_measurements": row["n_measurements"],
                }
            )
    with open(out_dir / "predictions.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(pred_rows[0].keys()))
        writer.writeheader()
        writer.writerows(pred_rows)

    (out_dir / "metrics.json").write_text(
        dump_strict_json(
            {
                "run_id": manifest.run_id,
                "selected_model": selection.selected_model,
                "selected_params": selection.selected_params,
                "results": results,
                "conformal": conformal.to_dict(),
                "leakage_contrast": leakage_contrast,
                "split_chemical_distance": distance_profiles,
            }
        )
        + "\n"
    )

    # Model artifact. Loaded only from this trusted local path; the API never
    # unpickles anything a user supplies (DECISIONS.md D10).
    with open(out_dir / "model.pkl", "wb") as handle:
        pickle.dump(
            {
                "run_id": manifest.run_id,
                "model": model,
                "model_name": selection.selected_model,
                "model_params": selection.selected_params,
                "feature_spec": features.fingerprint_spec(),
                "conformal": conformal.to_dict(),
                "errors_by_novelty": results["test"]["errors_by_novelty"],
                "training_reference": {
                    "smiles": [smiles[i] for i in idx["train"]],
                    "molecule_chembl_ids": [
                        rows[i]["representative_molecule_chembl_id"] for i in idx["train"]
                    ],
                    "pic50": [float(y[i]) for i in idx["train"]],
                    "n_measurements": [rows[i]["n_measurements"] for i in idx["train"]],
                },
            },
            handle,
            protocol=pickle.HIGHEST_PROTOCOL,
        )

    for name in ("predictions.csv", "metrics.json", "model.pkl"):
        manifest.record_output(name, out_dir / name)

    manifest.write(out_dir / "run_manifest.json")

    # Determinism self-check: identical input must give identical output.
    probe = X[idx["test"]][:1]
    a = float(model.predict(probe)[0])
    b = float(model.predict(probe)[0])
    determinism_ok = abs(a - b) <= config.DETERMINISM_TOLERANCE
    print(f"\nDeterminism self-check: {'PASS' if determinism_ok else 'FAIL'} (|diff| = {abs(a-b):.2e})")

    print(f"\nArtifacts written to {out_dir}")
    print(f"Run ID: {manifest.run_id}")
    return 0 if determinism_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
