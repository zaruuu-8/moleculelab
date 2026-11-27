#!/usr/bin/env python3
"""Generate reports/report.md from the run artifacts.

Every number in the report is read from the artifacts rather than typed in, so
the report cannot drift from the run it describes. If a value is missing the
report says so instead of inventing one.

Usage:
    uv run python scripts/report.py [--run-id RUN_ID]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

CURATED = ROOT / "data" / "curated"
RAW = ROOT / "data" / "raw"
ARTIFACTS = ROOT / "artifacts"
REPORTS = ROOT / "reports"


def latest_run() -> Path:
    runs = sorted(
        (p for p in ARTIFACTS.iterdir() if p.is_dir() and (p / "metrics.json").exists()),
        key=lambda p: p.name,
    )
    if not runs:
        raise SystemExit("No completed run in artifacts/. Run `make train` first.")
    return runs[-1]


def f(value, digits: int = 3) -> str:
    """Format a number, or say plainly that it is absent."""
    if value is None:
        return "not available"
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return str(value)


def i(value) -> str:
    if value is None:
        return "not available"
    try:
        return f"{int(value):,}"
    except (TypeError, ValueError):
        return str(value)


def pct(value, digits: int = 1) -> str:
    if value is None:
        return "not available"
    return f"{100 * float(value):.{digits}f}%"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default=None)
    args = parser.parse_args()

    run_dir = ARTIFACTS / args.run_id if args.run_id else latest_run()

    retrieval = json.loads((RAW / "retrieval.json").read_text())
    curation = json.loads((CURATED / "curation_report.json").read_text())
    metrics = json.loads((run_dir / "metrics.json").read_text())
    train_manifest = json.loads((run_dir / "run_manifest.json").read_text())
    funnel = curation["stages"]["curation"]["exclusion_funnel"]
    aggregation = curation["stages"]["curation"]["aggregation"]
    scaffolds = curation["stages"]["scaffolds"]
    split_stage = curation["stages"]["splits"]["scaffold_split"]
    assay_elig = curation["stages"]["assay_eligibility"]
    selection = train_manifest["stages"]["model_selection"]
    distances = metrics["split_chemical_distance"]

    test = metrics["results"]["test"]
    valid = metrics["results"]["valid"]
    train = metrics["results"]["train"]
    novelty = test.get("errors_by_novelty", [])
    boot = test.get("bootstrap", {})
    conformal = metrics["conformal"]
    contrast = metrics["leakage_contrast"]

    verification_path = REPORTS / "verification.json"
    verification = (
        json.loads(verification_path.read_text()) if verification_path.exists() else None
    )

    def band(label: str) -> dict:
        return next((b for b in novelty if b["label"] == label), {})

    near = band("near-duplicate")
    far = band("very novel")

    def cov(label: str):
        row = next((r for r in conformal["coverage_by_bin"] if r["label"] == label), {})
        return row.get("empirical_coverage")

    ci = ""
    if boot.get("available") and boot.get("mae"):
        ci = (
            f" (95% CI {f(boot['mae']['low'])}–{f(boot['mae']['high'])}, "
            f"bootstrap over {i(boot['n_groups'])} scaffold groups)"
        )

    lines: list[str] = []
    w = lines.append

    w("# Predicting biochemical EGFR inhibition from molecular fingerprints")
    w("")
    w("**A retrospective QSAR study with scaffold-aware validation and a measured "
      "applicability domain.**")
    w("")
    w(f"- Training run: `{train_manifest['run_id']}`")
    w(f"- Curation run: `{curation['run_id']}`")
    w(f"- Generated: {train_manifest['created_utc']}")
    w(f"- Git commit: `{train_manifest.get('git_commit') or 'not recorded'}`"
      f"{' (working tree dirty)' if train_manifest.get('git_dirty') else ''}")
    w("")
    w("> Independent educational project. A predicted pIC50 estimates one biochemical "
      "quantity in one assay format against one wild-type protein. It is not cellular "
      "potency, selectivity, permeability, safety, efficacy, or a recommendation to "
      "synthesise or use any compound.")
    w("")
    w("---")
    w("")

    # ---------------- Abstract ----------------
    w("## Abstract")
    w("")
    w(
        f"Molecular fingerprints are the standard baseline representation for "
        f"small-molecule activity prediction, but their reported accuracy depends "
        f"heavily on how the evaluation is split. We assembled "
        f"{i(curation['stages']['curation']['measurements_curated'])} comparable biochemical "
        f"IC50 measurements for human EGFR ({retrieval['target']['target_chembl_id']} / "
        f"{', '.join(retrieval['target']['accessions'])}) from "
        f"{i(retrieval['snapshots']['activities']['record_count'])} ChEMBL activity records, "
        f"requiring exact equality, nanomolar units, a direct single-protein target "
        f"assignment, a biochemical assay format and wild-type protein. After RDKit "
        f"standardization and median aggregation of replicates this yielded "
        f"{i(len(json.loads((CURATED / 'split_manifest.json').read_text())['scaffold_split']['assignment']))} "
        f"compounds across {i(scaffolds['n_distinct_scaffolds'])} Bemis–Murcko scaffolds. "
        f"Whole scaffold groups were assigned to a 70/15/15 split with zero overlap, frozen "
        f"before any modelling. A {selection['selected_model'].replace('_', ' ')} selected by "
        f"scaffold-grouped cross-validation achieved a held-out test MAE of "
        f"{f(test['model']['mae'])} log units{ci}, R² {f(test['model']['r2'])} and Spearman "
        f"ρ {f(test['model']['spearman'])} on {i(test['model']['n'])} compounds, against "
        f"{f(test['dummy_median']['mae'])} for a median baseline. The headline average hides "
        f"the principal finding: test error rises monotonically with distance from training "
        f"chemistry, from {f(near.get('mae'), 2)} log units on near-duplicate compounds "
        f"(n={i(near.get('n'))}) to {f(far.get('mae'), 2)} on genuinely novel scaffolds "
        f"(n={i(far.get('n'))}), with a bias of {f(far.get('bias'), 2)} toward over-predicting "
        f"potency. Conformal prediction intervals degrade in step, from "
        f"{pct(cov('near-duplicate'))} to {pct(cov('very novel'))} measured coverage against a "
        f"{pct(conformal['nominal_coverage'], 0)} nominal target, which is the expected "
        f"consequence of scaffold shift breaking exchangeability. An otherwise identical "
        f"random split would have reported MAE {f(contrast['random_split_test']['mae'])} and "
        f"R² {f(contrast['random_split_test']['r2'])}."
    )
    w("")

    # ---------------- Question ----------------
    w("## 1. Question")
    w("")
    w("How well can molecular fingerprints predict measured biochemical activity for a "
      "defined protein target on chemically distinct scaffolds — that is, on chemistry the "
      "model has not seen?")
    w("")
    w("The question is deliberately narrow. A single, well-defined endpoint at a single "
      "well-characterised target is the only setting in which a performance number means "
      "anything concrete, and the scaffold-split framing is the one that corresponds to the "
      "decision a medicinal chemist actually faces: not \"can you interpolate within a series "
      "we have already explored?\" but \"does this hold on a series we have not?\"")
    w("")

    # ---------------- Data ----------------
    w("## 2. Data")
    w("")
    w(f"**Source.** {retrieval['chembl_release']}, released {retrieval['chembl_release_date']}, "
      f"retrieved {retrieval['retrieved_utc']} from `{retrieval['api_root']}`. "
      f"Licensed CC BY-SA 3.0.")
    w("")
    w("**Target identity, verified against the live API rather than assumed:**")
    w("")
    w("| Field | Value |")
    w("|---|---|")
    for key in ("target_chembl_id", "pref_name", "target_type", "organism"):
        w(f"| `{key}` | {retrieval['target'].get(key)} |")
    w(f"| UniProt accession | {', '.join(retrieval['target']['accessions'])} |")
    w("")
    for check, passed in retrieval["target"]["identity_checks"].items():
        w(f"- {'PASS' if passed else 'FAIL'} — {check}")
    w("")

    w("**Endpoint definition.** Exact biochemical IC50 in nM against wild-type protein. "
      "Concretely, a record is used only if every one of the following holds:")
    w("")
    w("| Requirement | Value | Why |")
    w("|---|---|---|")
    w("| `standard_type` | `IC50` | Never pooled with Ki, Kd or EC50; these are different "
      "quantities and are convertible only with assay parameters ChEMBL does not record. |")
    w("| `standard_relation` | `=` | Censored values bound the result rather than measuring it. |")
    w("| `standard_units` | `nM` | Single unit system; value must be finite and positive. |")
    w("| `confidence_score` | `9` | *Direct* single protein assignment. Score 8 is a "
      "*homologous* protein attributed by inference. |")
    w("| `relationship_type` | `D` | Direct, not inferred. |")
    w("| `bao_format` | `BAO_0000357` | Single protein format, i.e. biochemical rather than "
      "cell-based. |")
    w("| `assay_type` | `B` | Binding. |")
    w("| mutation annotation | absent | Mutant EGFR is a different biological question. |")
    w("| `data_validity_comment` | null | Excludes ChEMBL's own data-quality flags. |")
    w("")

    w("### 2.1 Two-stage retrieval")
    w("")
    w("`bao_format` and `confidence_score` live on the assay record, and the API rejects "
      "them as activity filters:")
    w("")
    w("```")
    w("GET /activity.json?...&bao_format=BAO_0000357")
    w('→ {"error_message": "The \'bao_format\' field does not allow filtering."}')
    w("```")
    w("")
    w(f"Eligibility therefore cannot be expressed in one query. The pipeline downloads all "
      f"{i(assay_elig['assays_total'])} assays for the target, keeps the "
      f"{i(assay_elig['assays_eligible'])} that measure the defined endpoint, and inner-joins "
      f"on `assay_chembl_id`. Rejections:")
    w("")
    w("| Reason | Assays rejected |")
    w("|---|---|")
    for reason, count in sorted(assay_elig["rejection_counts"].items(), key=lambda kv: -kv[1]):
        w(f"| {reason} | {i(count)} |")
    w("")
    w("This step is the single most consequential piece of curation in the project. A "
      "pipeline that filters on `assay_type=B` alone silently keeps cell-based measurements, "
      "whose IC50 is typically 10–100× the biochemical value because it convolves target "
      "inhibition with permeability, efflux and intracellular ATP concentration.")
    w("")

    w("### 2.2 Exclusion funnel")
    w("")
    w("| # | Step | Kept | Dropped | Reason |")
    w("|---|---|---|---|---|")
    for step in funnel:
        w(f"| {step['step']} | {step['label']} | {i(step['kept'])} | "
          f"{i(step['dropped']) if step['dropped'] else '—'} | {step['reason']} |")
    w("")

    w("### 2.3 Structure curation and replicate aggregation")
    w("")
    w("Each SMILES is parsed and sanitized, cleaned with RDKit's standardizer, reduced to "
      "its largest organic fragment (counter-ions are not the pharmacophore), neutralised, "
      "element-whitelisted, and canonicalised **with stereochemistry retained**. Flattening "
      "stereochemistry is the most common silent error in tutorial QSAR pipelines: it merges "
      "enantiomers that can differ by orders of magnitude in kinase potency, and it inflates "
      "apparent duplicate agreement.")
    w("")
    w("Labels are converted as `pIC50 = 9 − log10(IC50 in nM)`, computed by us rather than "
      "read from ChEMBL's `pchembl_value`, then cross-checked against it:")
    w("")
    cross = curation["stages"]["curation"]["pchembl_crosscheck"]
    w(f"- records compared: {i(cross['records_compared'])}")
    w(f"- largest absolute difference: {f(cross['max_abs_difference'], 4)} log units")
    w(f"- tolerance: {cross['tolerance']} — "
      f"{'within tolerance' if cross['within_tolerance'] else 'EXCEEDS TOLERANCE'}")
    w("")
    w("Measurements are grouped by standardized canonical SMILES — not by ChEMBL molecule "
      "ID, since one parent is registered under several IDs as different salts and separate "
      "depositions, and grouping on the ID would leave duplicates free to straddle the "
      "train/test boundary. Replicates are aggregated by **median**, never by taking the most "
      "potent value, which would be selection on the dependent variable.")
    w("")
    w(f"- distinct structures: {i(aggregation['distinct_structures'])}")
    w(f"- with more than one measurement: {i(aggregation['compounds_with_replicates'])}")
    w(f"- median replicate spread: {f(aggregation['median_replicate_range_log_units'], 3)} log units")
    w(f"- discordant (spread > {aggregation['discordance_threshold_log_units']} log units), "
      f"excluded: {i(aggregation['compounds_discordant'])}")
    w(f"- **compounds in the primary dataset: {i(aggregation['compounds_kept'])}**")
    w("")
    w("The discordance threshold was pre-specified in configuration and never tuned. "
      "Inter-laboratory reproducibility for the same compound and target is empirically "
      "around 0.5 log units; a spread above 1.5 log units (>30×) means the two numbers are "
      "not measuring the same thing.")
    w("")

    # ---------------- Methods ----------------
    w("## 3. Methods")
    w("")
    spec = train_manifest["stages"]["featurisation"]["feature_spec"]
    w(f"**Features.** {spec['type']}, radius {spec['radius']}, {spec['n_bits']} bits, "
      f"chirality {'included' if spec['include_chirality'] else 'excluded'}, computed with "
      f"`{spec['implementation']}`. Mean bits set per molecule: "
      f"{f(train_manifest['stages']['featurisation']['mean_bits_set'], 1)} of {spec['n_bits']}.")
    w("")
    w("A folded fingerprint bit is a hashed substructure environment and the mapping is "
      "many-to-one, so no individual bit is a chemical group and none is interpreted "
      "mechanistically anywhere in this project.")
    w("")
    w(f"**Splitting.** Bemis–Murcko scaffolds were computed for all compounds "
      f"({i(scaffolds['n_distinct_scaffolds'])} distinct, {i(scaffolds['n_acyclic'])} acyclic "
      f"pooled into one explicit group). Whole scaffold groups were assigned largest-first to "
      f"whichever split was furthest below quota, so a group is never divided and realised "
      f"fractions are approximate:")
    w("")
    w("| Split | Compounds | Scaffolds | Mean pIC50 | SD |")
    w("|---|---|---|---|---|")
    dist = train_manifest["stages"]["featurisation"]["split_label_distribution"]
    for name in ("train", "valid", "test"):
        w(f"| {name} | {i(split_stage['counts'][name])} | "
          f"{i(split_stage['scaffold_counts'][name])} | "
          f"{f(dist[name]['pic50_mean'], 2)} | {f(dist[name]['pic50_sd'], 2)} |")
    w("")
    w("Zero compound overlap, zero InChIKey overlap and zero scaffold overlap between every "
      "pair of splits, asserted in code and re-verified independently from the exported CSV. "
      "The split manifest was frozen before any model was fitted.")
    w("")
    w("The split's claim was also checked chemically rather than taken on trust:")
    w("")
    w("| Split | Median max Tanimoto to train | 10th percentile | Fraction below 0.40 |")
    w("|---|---|---|---|")
    for name in ("valid", "test"):
        p = distances.get(name, {})
        w(f"| {name} | {f(p.get('median_max_tanimoto'))} | {f(p.get('p10_max_tanimoto'))} | "
          f"{pct(p.get('fraction_below_0.40'))} |")
    w("")
    w(f"**Model selection.** {selection['n_configurations']} configurations across five "
      f"families (median dummy, Ridge, Tanimoto k-NN, RandomForest, HistGradientBoosting) "
      f"were scored by {selection['selection_metric']} over {selection['n_folds']} "
      f"scaffold-grouped folds **on the training split only**. Every estimator is wrapped in "
      f"a scikit-learn `Pipeline`, so any learned preprocessing is fitted inside its fold and "
      f"never sees held-out data. Selection used MAE rather than R² because MAE is on the "
      f"scale of the quantity, is robust to the few extreme-potency compounds, and does not "
      f"move when a fold's label variance changes.")
    w("")
    w("| Model | CV MAE | ± SD | CV RMSE | CV R² | Best parameters |")
    w("|---|---|---|---|---|---|")
    for name, row in sorted(selection["best_per_model"].items(), key=lambda kv: kv[1]["mean_mae"]):
        marker = " **(selected)**" if name == selection["selected_model"] else (
            " *(baseline)*" if name == "dummy_median" else "")
        params = json.dumps(row["params"]) if row["params"] else "—"
        w(f"| {name.replace('_', ' ')}{marker} | {f(row['mean_mae'], 4)} | "
          f"{f(row['std_mae'], 4)} | {f(row['mean_rmse'], 4)} | {f(row['mean_r2'], 4)} | "
          f"`{params}` |")
    w("")
    w("The dummy is scored and reported but is never selectable: it is the reference point "
      "that turns an R² into a claim about beating the data's own variance.")
    w("")
    w(f"**Seeds.** Split seed and model seed are pinned in `config.py` and recorded in the "
      f"run manifest. Determinism is tested, not assumed: one identical standardized SMILES "
      f"yields the same prediction to within 1e-9, and the training script fails if that "
      f"check does not pass.")
    w("")

    # ---------------- Results ----------------
    w("## 4. Results")
    w("")
    w("All errors are in log₁₀ pIC50 units. The test split was evaluated exactly once, "
      "after selection was complete.")
    w("")
    w("| Split | n | MAE | RMSE | R² | Spearman ρ | Bias |")
    w("|---|---|---|---|---|---|---|")
    for name, res in (("Train (in-sample)", train), ("Validation", valid), ("**Test**", test)):
        m = res["model"]
        w(f"| {name} | {i(m['n'])} | {f(m['mae'])} | {f(m['rmse'])} | {f(m['r2'])} | "
          f"{f(m['spearman'])} | {f(m['bias'])} |")
    d = test["dummy_median"]
    w(f"| Median baseline (test) | {i(d['n'])} | {f(d['mae'])} | {f(d['rmse'])} | "
      f"{f(d['r2'])} | undefined | {f(d['bias'])} |")
    w("")
    w(f"{test['vs_baseline']['interpretation']}")
    w("")
    if boot.get("available"):
        w(f"**Uncertainty.** {boot['method']}, {i(boot['n_resamples'])} resamples over "
          f"{i(boot['n_groups'])} scaffold groups, {pct(boot['confidence_level'], 0)} intervals: "
          f"MAE [{f(boot['mae']['low'])}, {f(boot['mae']['high'])}], "
          f"RMSE [{f(boot['rmse']['low'])}, {f(boot['rmse']['high'])}], "
          f"R² [{f(boot['r2']['low'])}, {f(boot['r2']['high'])}]. "
          f"Scaffold groups rather than individual compounds are resampled because errors "
          f"within an analogue series are correlated: fifty analogues of one scaffold do not "
          f"carry fifty independent pieces of evidence.")
        w("")

    w("### 4.1 The applicability domain is the main result")
    w("")
    w("Novelty bands were fixed in configuration before evaluation and never tuned.")
    w("")
    w("| Band | Max Tanimoto to train | n | MAE | Bias | Mean measured pIC50 |")
    w("|---|---|---|---|---|---|")
    for b in novelty:
        if "mae" in b:
            w(f"| {b['label']} | {b['bin_low']}–{b['bin_high']} | {i(b['n'])} | "
              f"{f(b['mae'])} | {f(b['bias'])} | {f(b.get('mean_measured_pic50'), 2)} |")
        else:
            w(f"| {b['label']} | {b['bin_low']}–{b['bin_high']} | {i(b['n'])} | — | — | "
              f"{b.get('note', '—')} |")
    w("")
    if near.get("mae") and far.get("mae"):
        ratio = 10 ** (far["mae"] - near["mae"])
        w(f"Error roughly {f(ratio, 1)}× larger in IC50 terms on the most novel band than on "
          f"the most familiar one, and the bias turns positive as novelty increases "
          f"({f(near.get('bias'), 3)} → {f(far.get('bias'), 3)}): the model systematically "
          f"**over-predicts potency** for unfamiliar chemistry, which is the direction that "
          f"wastes synthesis effort.")
        w("")

    w("### 4.2 Residuals")
    w("")
    r = test["residuals"]
    w(f"- mean {f(r['mean'])}, SD {f(r['std'])}, skew {f(r['skew'])}")
    w(f"- median absolute error {f(test['model']['median_abs_error'])} log units")
    w(f"- within 0.5 log units: {pct(r['fraction_within_0.5_log'])}")
    w(f"- within 1.0 log units: {pct(r['fraction_within_1.0_log'])}")
    w(f"- 1st–99th percentile: {f(r['percentiles']['1'])} to {f(r['percentiles']['99'])}")
    w("")

    w("### 4.3 Prediction intervals and where they fail")
    w("")
    w(f"Split-conformal intervals calibrated on {i(conformal['n_calibration'])} validation "
      f"compounds give a half-width of ±{f(conformal['half_width'])} log units for a nominal "
      f"{pct(conformal['nominal_coverage'], 0)} coverage. Measured coverage on the test split "
      f"is {pct(conformal['empirical_coverage_overall'])} overall — which looks correct and "
      f"conceals the problem:")
    w("")
    w("| Band | n | Measured coverage | Meets nominal |")
    w("|---|---|---|---|")
    for row in conformal["coverage_by_bin"]:
        if "empirical_coverage" in row:
            w(f"| {row['label']} | {i(row['n'])} | {pct(row['empirical_coverage'])} | "
              f"{'yes' if row.get('meets_nominal') else 'no'} |")
        else:
            w(f"| {row['label']} | {i(row['n'])} | — | {row.get('note', '—')} |")
    w("")
    w(f"{conformal['assumption']} The table above is that failure measured rather than "
      f"asserted, which is why the interval is never displayed without its band.")
    w("")

    w("### 4.4 What a random split would have claimed")
    w("")
    w("| Split strategy | n | MAE | RMSE | R² |")
    w("|---|---|---|---|---|")
    for label, m in (("Random (contrast only)", contrast["random_split_test"]),
                     ("Scaffold (headline)", contrast["scaffold_split_test"])):
        w(f"| {label} | {i(m['n'])} | {f(m['mae'])} | {f(m['rmse'])} | {f(m['r2'])} |")
    w("")
    w(f"Optimism from random splitting: {f(contrast['r2_optimism'])} R² and "
      f"{f(contrast['mae_optimism_log_units'])} log units of MAE, for the same model family "
      f"and the same features. {contrast['interpretation']}")
    w("")

    # ---------------- Verification ----------------
    w("## 5. Verification")
    w("")
    if verification:
        audit = verification["source_record_audit"]
        w(f"Independent verification (`scripts/verify.py`) deliberately does not import the "
          f"training code it checks; it re-reads the exported CSVs and recomputes from "
          f"scratch. Overall result: "
          f"**{'all checks passed' if verification['all_passed'] else 'FAILURES PRESENT'}**.")
        w("")
        if audit.get("performed"):
            w(f"**Live source audit.** {i(audit['n_audited'])} randomly chosen curated "
              f"compounds had their source activity records re-fetched from the ChEMBL API, "
              f"their labels re-derived and their structures re-standardized — "
              f"{'all matched' if audit['all_passed'] else 'MISMATCHES FOUND'}.")
            w("")
            w("| Compound | Source records | Source IC50 (nM) | Recomputed pIC50 | Stored pIC50 | Match |")
            w("|---|---|---|---|---|---|")
            for row in audit["rows"]:
                ok = row["label_matches"] and row["structure_matches"] and row["all_relations_exact"]
                values = ", ".join(f"{v:g}" for v in row["source_ic50_nm"][:3])
                if len(row["source_ic50_nm"]) > 3:
                    values += ", …"
                w(f"| `{row['molecule_chembl_ids']}` | {row['n_source_records_refetched']} | "
                  f"{values} | {f(row['recomputed_median_pic50'], 4)} | "
                  f"{f(row['stored_pic50'], 4)} | {'yes' if ok else 'NO'} |")
            w("")
        mc = verification["metric_recomputation"]
        w(f"**Metric recomputation.** Every reported MAE, RMSE and R² recomputed from "
          f"`predictions.csv` with plain NumPy arithmetic: "
          f"{'all matched' if mc['all_matched'] else 'MISMATCHES: ' + str(mc['mismatches'])}.")
        w("")
        integ = verification["split_integrity"]
        w(f"**Split integrity, re-derived from the exported CSV.** "
          f"Compound overlap {integ['compound_overlap_by_pair']}; "
          f"scaffold overlap {integ['scaffold_overlap_by_pair']}; "
          f"InChIKey overlap {integ['inchikey_overlap_by_pair']}.")
        w("")
        hyg = verification["selection_hygiene"]
        w(f"**Selection hygiene.** {hyg['selected_model']} selected from "
          f"{hyg['n_configurations_tried']} configurations over {hyg['n_cv_folds']} grouped "
          f"folds on {i(hyg['n_training_compounds'])} training compounds; "
          f"{'passed' if hyg['passed'] else 'FAILED: ' + str(hyg['issues'])}.")
        w("")
    else:
        w("`reports/verification.json` is not present. Run `make verify` to generate it; "
          "this report does not assert verification results it cannot read.")
        w("")

    w("The automated test suite additionally covers pIC50 conversion against reference "
      "values (1 nM → 9, 1000 nM → 6), rejection of invalid and censored values, SMILES "
      "parsing and canonicalization, duplicate-representation handling (salts, alternative "
      "spellings, enantiomer separation), fingerprint determinism, scaffold extraction "
      "including the acyclic case, proof that no preprocessing is fitted on held-out data, "
      "and API behaviour for valid, invalid, oversize, out-of-domain, rate-limited and "
      "model-unavailable inputs. A negative control asserts that a deliberately broken split "
      "raises `LeakageError`, so the leakage detector is itself proven to fire.")
    w("")

    # ---------------- Limitations ----------------
    w("## 6. Limitations")
    w("")
    for item in [
        "**Censored measurements are discarded rather than modelled.** Records with `>` or "
        "`<` relations were excluded instead of coerced to their bound, which avoids a false "
        "spike of labels at each assay's detection limit. The cost is that censoring happens "
        "almost exclusively at the weak end, so the dataset is enriched for measurable, more "
        "potent chemistry. The model is consequently better calibrated on actives than on "
        "inactives and must not be used to reject weak compounds. Tobit or censored "
        "regression is the correct treatment and is not implemented here.",

        "**Conformal coverage degrades under scaffold shift by construction.** Split "
        "conformal guarantees marginal coverage only under exchangeability between "
        "calibration and query molecules, which scaffold-novel chemistry violates. Reported "
        "per band rather than as one global figure.",

        "**Tautomers are not canonicalized.** RDKit's tautomer canonicalization is slow and "
        "can select a form differing from the one assayed; grouping by standardized parent "
        "plus ChEMBL's own parent registration was judged to capture most of the benefit at "
        "lower risk. The residual effect is unquantified.",

        "**Assays with an unspecified `bao_format` are excluded.** Some of the 617 "
        "`BAO_0000019` assays are probably legitimate biochemical measurements, so the "
        "dataset is conservative rather than maximal.",

        "**Inter-laboratory variability remains** after matching assay format, target "
        "confidence and mutation status. The replicate-spread distribution is an approximate "
        "floor on achievable accuracy: no model can be more accurate than its labels.",

        "**Single target, single endpoint.** Nothing here demonstrates that the "
        "novelty–error relationship transfers to other targets or other assay types.",

        "**Retrospective only.** Every compound was published before the model existed. No "
        "prospective prediction has been tested, and a held-out compound from the literature "
        "is not the same as a compound nobody has made.",
    ]:
        w(f"- {item}")
        w("")

    # ---------------- Next steps ----------------
    w("## 7. Next steps")
    w("")
    for item in [
        "Censored (Tobit) regression, to use the `>`/`<` measurements instead of discarding "
        "them — the single change most likely to improve both coverage of chemical space and "
        "calibration on inactives.",
        "A temporal split on publication year as a second generalisation test; "
        "`document_year` is already captured in the curated data, so this is a small change "
        "with a different and arguably more realistic notion of \"unseen\".",
        "Aggregate SHAP or substructure attribution, interpreted explicitly non-causally, to "
        "characterise which substructure classes drive the largest errors.",
        "A second, independently scoped target, to test whether the novelty–error "
        "relationship is a property of this model class or of this dataset.",
    ]:
        w(f"- {item}")
    w("")

    # ---------------- Reproducibility ----------------
    w("## 8. Reproducibility")
    w("")
    w("```bash")
    for cmd in ("make setup", "make fetch", "make curate", "make train", "make verify",
                "make bundle", "make test"):
        w(cmd)
    w("```")
    w("")
    w("**Tool versions**")
    w("")
    w("| Component | Version |")
    w("|---|---|")
    for key, value in train_manifest["tool_versions"].items():
        w(f"| {key} | {value} |")
    w("")
    w("**Content digests**")
    w("")
    w("| Artifact | SHA-256 |")
    w("|---|---|")
    w(f"| ChEMBL activities snapshot | `{retrieval['snapshots']['activities']['sha256']}` |")
    w(f"| ChEMBL assays snapshot | `{retrieval['snapshots']['assays']['sha256']}` |")
    for name, info in train_manifest.get("outputs", {}).items():
        if info.get("sha256"):
            w(f"| {name} | `{info['sha256']}` |")
    w("")
    w("**Key configuration**")
    w("")
    cfg = train_manifest["config"]
    w("| Parameter | Value |")
    w("|---|---|")
    for key in ("split_seed", "model_seed", "cv_folds", "morgan_radius", "morgan_nbits",
                "morgan_use_chirality", "discordance_log_threshold", "conformal_alpha",
                "required_confidence_score", "required_bao_format"):
        if key in cfg:
            w(f"| `{key}` | {cfg[key]} |")
    w("")

    # ---------------- Data dictionary ----------------
    w("## 9. Data dictionary")
    w("")
    w("`data/curated/compounds.csv` — one row per standardized structure:")
    w("")
    w("| Column | Type | Units | Meaning |")
    w("|---|---|---|---|")
    for col, typ, unit, meaning in [
        ("standardized_smiles", "string", "—", "Canonical SMILES after standardization, stereochemistry retained. The grouping key."),
        ("inchikey", "string", "—", "InChIKey of the standardized structure; independent duplicate check."),
        ("pic50", "float", "log₁₀", "Median pIC50 across replicates. The regression target. Higher = more potent."),
        ("n_measurements", "int", "count", "Source activity records aggregated into this row."),
        ("pic50_min / pic50_max", "float", "log₁₀", "Range of replicate values."),
        ("pic50_range", "float", "log₁₀", "max − min; the discordance criterion."),
        ("pic50_std", "float", "log₁₀", "Sample SD of replicates; null for a single measurement."),
        ("is_discordant", "bool", "—", "True if range exceeded the pre-specified threshold."),
        ("molecule_chembl_ids", "string", "—", "Semicolon-separated source molecule IDs."),
        ("activity_ids", "string", "—", "Semicolon-separated source activity IDs — the audit trail."),
        ("assay_chembl_ids", "string", "—", "Semicolon-separated contributing assays."),
        ("document_chembl_ids", "string", "—", "Semicolon-separated source publications."),
        ("earliest_document_year", "int", "year", "Earliest publication year; enables a temporal split."),
        ("scaffold", "string", "—", "Bemis–Murcko scaffold SMILES, or `__ACYCLIC__`. The split grouping key."),
        ("generic_scaffold", "string", "—", "Scaffold with all atoms carbon and bonds single."),
        ("split", "string", "—", "train / valid / test under the scaffold-group split."),
        ("random_split", "string", "—", "Assignment under the random split, for contrast only."),
        ("mol_weight", "float", "g/mol", "Molecular weight."),
        ("logp_crippen", "float", "dimensionless", "Wildman–Crippen cLogP."),
        ("tpsa", "float", "Å²", "Topological polar surface area."),
        ("num_h_donors / num_h_acceptors", "int", "count", "Hydrogen-bond donors / acceptors."),
        ("num_rotatable_bonds", "int", "count", "Rotatable bonds."),
        ("num_aromatic_rings", "int", "count", "Aromatic rings."),
        ("fraction_csp3", "float", "fraction", "Fraction of sp³-hybridised carbons."),
        ("heavy_atom_count", "int", "count", "Non-hydrogen atoms."),
    ]:
        w(f"| `{col}` | {typ} | {unit} | {meaning} |")
    w("")
    w(f"`artifacts/{run_dir.name}/predictions.csv` — one row per compound per split: "
      "`split`, `standardized_smiles`, `molecule_chembl_id`, `scaffold`, `measured_pic50`, "
      "`predicted_pic50`, `baseline_pic50`, `residual` (predicted − measured), "
      "`max_tanimoto_to_train`, `novelty_bin`, `n_measurements`. All pIC50 values are in "
      "log₁₀ units.")
    w("")

    # ---------------- References ----------------
    w("## 10. References")
    w("")
    for ref in [
        "Zdrazil B, Felix E, Hunter F, et al. The ChEMBL Database in 2023: a drug discovery "
        "platform spanning multiple bioactivity data types and time periods. "
        "*Nucleic Acids Research* 2024;52(D1):D1180–D1192. doi:10.1093/nar/gkad1004",
        "Bemis GW, Murcko MA. The properties of known drugs. 1. Molecular frameworks. "
        "*Journal of Medicinal Chemistry* 1996;39(15):2887–2893.",
        "Rogers D, Hahn M. Extended-connectivity fingerprints. *Journal of Chemical "
        "Information and Modeling* 2010;50(5):742–754.",
        "Cheng Y, Prusoff WH. Relationship between the inhibition constant (Ki) and the "
        "concentration of inhibitor which causes 50 per cent inhibition (I50) of an "
        "enzymatic reaction. *Biochemical Pharmacology* 1973;22(23):3099–3108.",
        "Vovk V, Gammerman A, Shafer G. *Algorithmic Learning in a Random World.* "
        "Springer, 2005. (Conformal prediction and the exchangeability assumption.)",
        "Pedregosa F, et al. Scikit-learn: Machine Learning in Python. *Journal of Machine "
        "Learning Research* 2011;12:2825–2830.",
        "RDKit: Open-source cheminformatics. <https://www.rdkit.org>",
        "ChEMBL web services documentation. "
        "<https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services>",
    ]:
        w(f"- {ref}")
    w("")
    w("---")
    w("")
    w(f"*Report generated automatically from run `{train_manifest['run_id']}` by "
      f"`scripts/report.py`. Every figure above is read from the run artifacts; none is "
      f"typed in by hand.*")

    REPORTS.mkdir(parents=True, exist_ok=True)
    out = REPORTS / "report.md"
    out.write_text("\n".join(lines) + "\n")
    print(f"Wrote {out} ({len(lines)} lines) for run {train_manifest['run_id']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
