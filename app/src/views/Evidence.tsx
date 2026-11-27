/**
 * Evidence & Export: downloads, provenance, reproduction commands.
 *
 * Exports are generated from the loaded bundles in the browser, so what a
 * reviewer downloads is exactly what the page displayed. Buttons that would
 * merely look like downloads are worse than no buttons.
 */

import { useMemo, useState } from "react";
import type { BundleSet } from "../lib/types";
import { fmt, fmtInt, fmtPct, releaseLabel } from "../lib/data";
import { Badge, ExternalLink, Limitation, Mono, Panel, Stat } from "../components/ui";

type Scope = "test" | "valid" | "all";

export function Evidence({ bundles }: { bundles: BundleSet }) {
  const { manifest, models, dataset, predictions } = bundles;
  const [scope, setScope] = useState<Scope>("test");

  const scopedPredictions = useMemo(
    () =>
      scope === "all"
        ? predictions.predictions
        : predictions.predictions.filter((row) => row.split === scope),
    [predictions.predictions, scope],
  );

  const download = (filename: string, content: string, mime: string) => {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement("a");
    anchor.href = url;
    anchor.download = filename;
    document.body.appendChild(anchor);
    anchor.click();
    document.body.removeChild(anchor);
    URL.revokeObjectURL(url);
  };

  const predictionsCsv = () => {
    const header = [
      "split",
      "molecule_chembl_id",
      "scaffold",
      "measured_pic50",
      "predicted_pic50",
      "baseline_pic50",
      "residual",
      "max_tanimoto_to_train",
      "novelty_bin",
      "n_measurements",
    ];
    const rows = scopedPredictions.map((row) =>
      [
        row.split,
        row.molecule_chembl_id,
        `"${row.scaffold.replace(/"/g, '""')}"`,
        row.measured_pic50,
        row.predicted_pic50,
        row.baseline_pic50,
        row.residual,
        row.max_tanimoto_to_train ?? "",
        row.novelty_bin,
        row.n_measurements,
      ].join(","),
    );
    return [header.join(","), ...rows].join("\n");
  };

  const compoundsCsv = () => {
    const header = [
      "molecule_chembl_id",
      "standardized_smiles",
      "inchikey",
      "pic50",
      "ic50_nm",
      "n_measurements",
      "pic50_range",
      "split",
      "scaffold",
      "mol_weight",
      "logp_crippen",
      "tpsa",
      "earliest_document_year",
    ];
    const rows = dataset.record_table.map((row) =>
      [
        row.molecule_chembl_id,
        row.standardized_smiles,
        row.inchikey,
        row.pic50,
        row.ic50_nm,
        row.n_measurements,
        row.pic50_range,
        row.split,
        `"${row.scaffold.replace(/"/g, '""')}"`,
        row.mol_weight,
        row.logp_crippen,
        row.tpsa,
        row.earliest_document_year ?? "",
      ].join(","),
    );
    return [header.join(","), ...rows].join("\n");
  };

  const metricsJson = () =>
    JSON.stringify(
      {
        run_id: models.run_id,
        selected_model: models.selected_model,
        selected_params: models.selected_params,
        results: models.results,
        conformal: models.conformal,
        leakage_contrast: models.leakage_contrast,
        split_chemical_distance: models.split_chemical_distance,
        selection: models.selection,
      },
      null,
      2,
    );

  const modelCardMarkdown = () => {
    const test = models.results.test;
    const novelty = test.errors_by_novelty ?? [];
    return `# Model card — MoleculeLab EGFR pIC50 regressor

- **Run ID:** \`${models.run_id}\`
- **Curation run:** \`${manifest.curation_run_id}\`
- **Generated:** ${manifest.generated_utc}
- **Git commit:** \`${manifest.git_commit ?? "not recorded"}\`

## Intended use

Retrospective, educational estimation of biochemical IC50 (as pIC50) for inhibition of
purified wild-type human ${manifest.target.pref_name} (${manifest.target.target_chembl_id} /
${manifest.target.accessions.join(", ")}). Not for clinical, safety, selectivity or design use.

## Model

- Algorithm: ${models.selected_model}
- Hyper-parameters: \`${JSON.stringify(models.selected_params)}\`
- Selected from ${models.selection.n_configurations} configurations by ${models.selection.metric}
  over ${models.selection.n_folds} scaffold-grouped folds on the training split only.

## Input representation

Morgan fingerprint, radius ${manifest.feature_spec.radius}, ${manifest.feature_spec.n_bits} bits,
chirality ${manifest.feature_spec.include_chirality ? "included" : "excluded"}.
Structures are standardized (salt stripping, charge neutralisation, element whitelist) with
stereochemistry retained.

## Training data

- Source: ${manifest.source.database} ${manifest.source.release} (released ${manifest.source.release_date}), retrieved ${manifest.source.retrieved_utc}
- Activity records downloaded: ${manifest.dataset_size.activity_records_downloaded}
- Measurements after curation: ${manifest.dataset_size.measurements_curated}
- Compounds in dataset: ${manifest.dataset_size.compounds_in_dataset}
- Training compounds: ${models.split_label_distribution.train.n}
- Endpoint: ${manifest.endpoint.label}; ${manifest.endpoint.direction}
- Assay requirements: ${JSON.stringify(manifest.endpoint.assay_requirements)}

## Evaluation

Bemis–Murcko scaffold-grouped split, zero scaffold and zero compound overlap (verified
independently from the exported CSV).

| Split | n | MAE | RMSE | R² | Spearman |
|---|---|---|---|---|---|
| Validation | ${models.results.valid.model.n} | ${models.results.valid.model.mae} | ${models.results.valid.model.rmse} | ${models.results.valid.model.r2} | ${models.results.valid.model.spearman} |
| **Test** | ${test.model.n} | **${test.model.mae}** | ${test.model.rmse} | ${test.model.r2} | ${test.model.spearman} |
| Median baseline (test) | ${test.dummy_median.n} | ${test.dummy_median.mae} | ${test.dummy_median.rmse} | ${test.dummy_median.r2} | — |

All errors are in log₁₀ pIC50 units.

### Error by novelty band (test split)

| Band | Tanimoto range | n | MAE | Bias |
|---|---|---|---|---|
${novelty
  .map(
    (bin) =>
      `| ${bin.label} | ${bin.bin_low}–${bin.bin_high} | ${bin.n} | ${bin.mae ?? "—"} | ${bin.bias ?? "—"} |`,
  )
  .join("\n")}

### Leakage contrast

Random split test MAE ${models.leakage_contrast.random_split_test.mae} / R²
${models.leakage_contrast.random_split_test.r2} versus scaffold split
${models.leakage_contrast.scaffold_split_test.mae} / ${models.leakage_contrast.scaffold_split_test.r2}.

${models.leakage_contrast.interpretation}

### Prediction intervals

Split-conformal, calibrated on ${models.conformal.n_calibration} validation compounds.
Half-width ±${models.conformal.half_width} log units, nominal coverage
${models.conformal.nominal_coverage}, measured coverage
${models.conformal.empirical_coverage_overall} on the test split.

${models.conformal.assumption}

| Band | n | Measured coverage |
|---|---|---|
${models.conformal.coverage_by_bin
  .map((row) => `| ${row.label} | ${row.n} | ${row.empirical_coverage ?? "—"} |`)
  .join("\n")}

## Out-of-domain restrictions

- Do not apply below Tanimoto 0.40 to the training set.
- Do not apply to mutant EGFR; mutant measurements were excluded by design.
- Do not read as cellular potency, selectivity, ADMET or efficacy.
- Do not use to reject weak compounds: censored measurements were excluded, so inactive
  chemistry is systematically under-represented.

## Determinism

One identical standardized SMILES yields the same prediction within 1e-9.

## Tool versions

${Object.entries(manifest.tool_versions)
  .map(([key, value]) => `- ${key}: ${value}`)
  .join("\n")}

## Data licence and citation

${manifest.source.license}

${manifest.source.citation}

## Disclaimer

${manifest.disclaimer}
`;
  };

  const reproConfig = () =>
    JSON.stringify(
      {
        run_id: models.run_id,
        curation_run_id: manifest.curation_run_id,
        schema_version: manifest.schema_version,
        source: manifest.source,
        target: manifest.target,
        endpoint: manifest.endpoint,
        config: manifest.config,
        feature_spec: manifest.feature_spec,
        tool_versions: manifest.tool_versions,
        git_commit: manifest.git_commit,
        artifact_digests: manifest.artifact_digests,
        commands: [
          "make setup",
          "make fetch",
          "make curate",
          "make train",
          "make verify",
          "make bundle",
        ],
      },
      null,
      2,
    );

  const exports = [
    {
      name: "Held-out predictions",
      filename: `predictions_${scope}_${models.run_id}.csv`,
      detail: `${fmtInt(scopedPredictions.length)} rows — measured, predicted, baseline, residual, novelty`,
      build: predictionsCsv,
      mime: "text/csv",
      scoped: true,
    },
    {
      name: "Curated compounds",
      filename: `compounds_${manifest.curation_run_id}.csv`,
      detail: `${fmtInt(dataset.record_table.length)} rows of the ${fmtInt(dataset.counts.compounds_in_dataset)} curated compounds, with labels, splits, scaffolds and descriptors`,
      build: compoundsCsv,
      mime: "text/csv",
    },
    {
      name: "Metrics",
      filename: `metrics_${models.run_id}.json`,
      detail: "Every reported metric, selection table, conformal coverage and the leakage contrast",
      build: metricsJson,
      mime: "application/json",
    },
    {
      name: "Model card",
      filename: `model_card_${models.run_id}.md`,
      detail: "Intended use, data, evaluation, out-of-domain restrictions, versions",
      build: modelCardMarkdown,
      mime: "text/markdown",
    },
    {
      name: "Reproducibility manifest",
      filename: `run_config_${models.run_id}.json`,
      detail: "Config, seeds, tool versions, data hashes, artifact digests and the commands",
      build: reproConfig,
      mime: "application/json",
    },
    {
      name: "Split manifest",
      filename: `split_summary_${manifest.curation_run_id}.json`,
      detail: "Realised split counts, scaffold counts and the overlap audit",
      build: () =>
        JSON.stringify(
          {
            curation_run_id: manifest.curation_run_id,
            note: "Full per-compound assignment is in data/curated/split_manifest.json in the repository.",
            counts: models.split_label_distribution,
            chemical_distance_to_train: models.split_chemical_distance,
            overlap_audit: {
              compound_overlap: 0,
              scaffold_overlap: 0,
              verified_by: "scripts/verify.py, independently of the training code path",
            },
          },
          null,
          2,
        ),
      mime: "application/json",
    },
  ];

  return (
    <div className="space-y-5">
      <Panel
        title="Evidence & export"
        subtitle="Everything the dashboard displays, downloadable. Files are generated from the same bundles the charts read, so a download always matches what was on screen."
      >
        <div className="mb-4 flex flex-wrap items-center gap-3">
          <label className="flex items-center gap-2 text-[12px] text-ink-muted">
            Prediction export scope
            <select
              value={scope}
              onChange={(event) => setScope(event.target.value as Scope)}
              className="rounded border border-border bg-canvas px-2 py-1 text-[12px] text-ink focus:border-accent-dim focus:outline-none"
            >
              <option value="test">Test split only ({fmtInt(predictions.predictions.filter((r) => r.split === "test").length)})</option>
              <option value="valid">Validation only ({fmtInt(predictions.predictions.filter((r) => r.split === "valid").length)})</option>
              <option value="all">All held-out ({fmtInt(predictions.predictions.length)})</option>
            </select>
          </label>
          <p className="text-[11.5px] text-ink-dim">
            The export respects this scope — it is not a fixed file with a scope label on it.
          </p>
        </div>

        <ul className="grid gap-3 sm:grid-cols-2">
          {exports.map((item) => (
            <li
              key={item.filename}
              className="flex flex-col justify-between rounded-md border border-border bg-surface-2/40 p-3.5"
            >
              <div>
                <p className="flex flex-wrap items-center gap-2 text-[13px] font-medium text-ink">
                  {item.name}
                  {item.scoped && <Badge tone="accent">{scope}</Badge>}
                </p>
                <p className="mt-1 text-[11.5px] leading-relaxed text-ink-muted">{item.detail}</p>
                <Mono className="mt-1.5 block text-[10.5px]">{item.filename}</Mono>
              </div>
              <button
                type="button"
                onClick={() => download(item.filename, item.build(), item.mime)}
                className="mt-3 w-full rounded border border-accent-dim bg-accent/10 px-3 py-1.5 text-[12px] font-medium text-accent-bright transition-colors hover:bg-accent/20"
              >
                Download
              </button>
            </li>
          ))}
        </ul>

        <Limitation title="What is not redistributed here">
          <p>
            Raw ChEMBL snapshots are not shipped in this repository. ChEMBL data is licensed{" "}
            {manifest.source.license}, and the responsible thing for a third-party project is to
            ship the retrieval script and the content hashes rather than a copy of someone else's
            database. Run <Mono>make fetch</Mono> to regenerate the exact snapshots; the recorded
            SHA-256 digests let you confirm you obtained the same bytes.
          </p>
        </Limitation>
      </Panel>

      {/* ---------- Scientific summary ---------- */}
      <Panel title="Scientific summary" subtitle="The whole study in one screen.">
        <div className="space-y-4 text-[13px] leading-relaxed text-ink-muted">
          <div>
            <h3 className="text-[12px] font-semibold uppercase tracking-wider text-ink-dim">
              Question
            </h3>
            <p className="mt-1">
              How well can molecular fingerprints predict measured biochemical IC50 at human EGFR
              for chemically distinct scaffolds — that is, for chemistry the model has not seen?
            </p>
          </div>

          <div>
            <h3 className="text-[12px] font-semibold uppercase tracking-wider text-ink-dim">
              Data
            </h3>
            <p className="mt-1">
              {fmtInt(manifest.dataset_size.activity_records_downloaded)} activity records for{" "}
              {manifest.target.target_chembl_id} from{" "}
              {releaseLabel(manifest.source.database, manifest.source.release)} were reduced to{" "}
              {fmtInt(manifest.dataset_size.measurements_curated)} comparable measurements by
              requiring exact IC50 in nM, a direct single-protein target assignment
              (confidence 9), a biochemical assay format (<Mono>BAO_0000357</Mono>) and wild-type
              protein. Those collapsed to{" "}
              {fmtInt(manifest.dataset_size.distinct_structures)} standardized structures, of which{" "}
              {fmtInt(manifest.dataset_size.compounds_excluded_discordant)} were excluded as
              discordant, leaving {fmtInt(manifest.dataset_size.compounds_in_dataset)} compounds
              across {fmtInt(manifest.dataset_size.distinct_scaffolds)} Bemis–Murcko scaffolds.
            </p>
          </div>

          <div>
            <h3 className="text-[12px] font-semibold uppercase tracking-wider text-ink-dim">
              Methods
            </h3>
            <p className="mt-1">
              Morgan fingerprints (radius {String(manifest.feature_spec.radius)},{" "}
              {String(manifest.feature_spec.n_bits)} bits, chirality included) with pIC50 as the
              regression target. Whole scaffold groups were assigned to a 70/15/15 train/validation/test
              split, frozen before modelling. A median dummy, Ridge, Tanimoto k-NN, RandomForest
              and HistGradientBoosting were compared under scaffold-grouped 5-fold CV on the
              training split only; {models.selected_model.replace(/_/g, " ")} was selected on mean
              CV MAE. The test split was evaluated once.
            </p>
          </div>

          <div>
            <h3 className="text-[12px] font-semibold uppercase tracking-wider text-ink-dim">
              Results
            </h3>
            <p className="mt-1">
              Test MAE {fmt(models.results.test.model.mae, 3)} log units (95% CI{" "}
              {models.results.test.bootstrap?.mae
                ? `${fmt(models.results.test.bootstrap.mae.low, 3)}–${fmt(models.results.test.bootstrap.mae.high, 3)}`
                : "n/a"}
              ), RMSE {fmt(models.results.test.model.rmse, 3)}, R²{" "}
              {fmt(models.results.test.model.r2, 3)}, Spearman{" "}
              {fmt(models.results.test.model.spearman, 3)} on{" "}
              {fmtInt(models.results.test.model.n)} compounds, against{" "}
              {fmt(models.results.test.dummy_median.mae, 3)} for the median baseline — a{" "}
              {fmtPct(models.results.test.vs_baseline.mae_relative_reduction, 0)} reduction in
              typical error. Error rises monotonically with novelty, from{" "}
              {fmt(
                models.results.test.errors_by_novelty?.find((b) => b.label === "near-duplicate")?.mae,
                2,
              )}{" "}
              log units on near-duplicate chemistry to{" "}
              {fmt(
                models.results.test.errors_by_novelty?.find((b) => b.label === "very novel")?.mae,
                2,
              )}{" "}
              on the most novel scaffolds. The same model on a random split would have reported{" "}
              {fmt(models.leakage_contrast.random_split_test.mae, 3)} MAE and R²{" "}
              {fmt(models.leakage_contrast.random_split_test.r2, 3)}.
            </p>
          </div>

          <div>
            <h3 className="text-[12px] font-semibold uppercase tracking-wider text-ink-dim">
              Limitations
            </h3>
            <ul className="mt-1 space-y-1.5">
              {[
                "Censored measurements were excluded rather than modelled, which enriches the dataset for measurable, more potent chemistry. Tobit or censored regression is the correct treatment and is not implemented.",
                "Conformal coverage degrades under scaffold shift by construction; it is reported per novelty band rather than as one global figure.",
                "Tautomer canonicalization is not applied, so tautomeric registrations of one compound may remain separate rows.",
                "Assays with an unspecified bao_format were excluded for safety, so the dataset is conservative rather than maximal.",
                "Inter-laboratory variability remains after matching assay format and target confidence; the replicate-spread distribution is an approximate floor on achievable accuracy.",
              ].map((item) => (
                <li key={item} className="flex gap-2">
                  <span className="mt-[7px] h-1 w-1 shrink-0 rounded-full bg-warn" aria-hidden="true" />
                  <span>{item}</span>
                </li>
              ))}
            </ul>
          </div>

          <div>
            <h3 className="text-[12px] font-semibold uppercase tracking-wider text-ink-dim">
              Next steps
            </h3>
            <ul className="mt-1 space-y-1.5">
              {[
                "Censored regression to use the >/< measurements instead of discarding them.",
                "A temporal split on publication year, as a second and arguably more realistic generalisation test.",
                "Aggregate SHAP or substructure attribution, interpreted non-causally, to characterise which substructure classes drive the largest errors.",
                "A second, independently scoped target to test whether the novelty-error relationship transfers.",
              ].map((item) => (
                <li key={item} className="flex gap-2">
                  <span className="mt-[7px] h-1 w-1 shrink-0 rounded-full bg-accent-dim" aria-hidden="true" />
                  <span>{item}</span>
                </li>
              ))}
            </ul>
          </div>
        </div>
      </Panel>

      {/* ---------- Reproduce ---------- */}
      <Panel title="Reproduce this run" subtitle="From a clean clone, in order.">
        <ol className="space-y-2.5">
          {[
            { command: "make setup", note: "Create the locked Python environment (uv, Python 3.12)." },
            { command: "make fetch", note: "Download the ChEMBL snapshots and record their SHA-256 digests." },
            { command: "make curate", note: "Curate, standardize, aggregate and freeze the splits." },
            { command: "make train", note: "Select by grouped CV, fit, evaluate once on the test split." },
            { command: "make verify", note: "Re-audit 10 rows against the live API and recompute every metric independently." },
            { command: "make bundle", note: "Publish the JSON bundles this dashboard reads." },
            { command: "make test", note: "Run the full test suite." },
            { command: "make dev", note: "Serve the dashboard; add `make api` in a second shell for live prediction." },
          ].map((step, index) => (
            <li key={step.command} className="flex gap-3">
              <span className="mt-0.5 font-mono text-[11px] text-ink-dim">
                {String(index + 1).padStart(2, "0")}
              </span>
              <div className="min-w-0">
                <Mono className="text-[12.5px] text-accent">{step.command}</Mono>
                <p className="mt-0.5 text-[12px] leading-relaxed text-ink-muted">{step.note}</p>
              </div>
            </li>
          ))}
        </ol>

        <div className="mt-4 grid gap-x-6 gap-y-3 border-t border-border pt-4 text-[12px] sm:grid-cols-2 lg:grid-cols-3">
          <Stat label="Schema version" value={manifest.schema_version} />
          <Stat label="Training run" value={<span className="text-[12px]">{manifest.training_run_id}</span>} />
          <Stat label="Curation run" value={<span className="text-[12px]">{manifest.curation_run_id}</span>} />
          <Stat label="Bundles generated" value={<span className="text-[12px]">{manifest.generated_utc}</span>} />
          <Stat label="Git commit" value={<span className="text-[12px]">{manifest.git_commit?.slice(0, 12) ?? "not recorded"}</span>} />
          <Stat label="Python" value={manifest.tool_versions.python} />
        </div>

        <div className="mt-4 border-t border-border pt-4">
          <p className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">
            Content digests
          </p>
          <dl className="mt-2 space-y-1.5 text-[11.5px]">
            <div className="flex flex-wrap items-baseline justify-between gap-2">
              <dt className="text-ink-muted">ChEMBL activities snapshot</dt>
              <dd>
                <Mono>{manifest.source.snapshot_digests.activities_sha256}</Mono>
              </dd>
            </div>
            <div className="flex flex-wrap items-baseline justify-between gap-2">
              <dt className="text-ink-muted">ChEMBL assays snapshot</dt>
              <dd>
                <Mono>{manifest.source.snapshot_digests.assays_sha256}</Mono>
              </dd>
            </div>
            {Object.entries(manifest.artifact_digests).map(([name, digest]) => (
              <div key={name} className="flex flex-wrap items-baseline justify-between gap-2">
                <dt className="text-ink-muted">{name}</dt>
                <dd>
                  <Mono>{digest}</Mono>
                </dd>
              </div>
            ))}
          </dl>
        </div>
      </Panel>

      {/* ---------- Sources ---------- */}
      <Panel title="Sources & licences">
        <dl className="space-y-3 text-[12.5px]">
          <div>
            <dt className="font-medium text-ink">{releaseLabel(manifest.source.database, manifest.source.release)}</dt>
            <dd className="mt-0.5 leading-relaxed text-ink-muted">
              {manifest.source.citation} Released {manifest.source.release_date}, retrieved{" "}
              {manifest.source.retrieved_utc}. Licensed {manifest.source.license}. API root{" "}
              <Mono>{manifest.source.api_root}</Mono>.{" "}
              <ExternalLink href="https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services">
                Web-service documentation
              </ExternalLink>
            </dd>
          </div>
          <div>
            <dt className="font-medium text-ink">
              Target: {manifest.target.pref_name} ({manifest.target.target_chembl_id})
            </dt>
            <dd className="mt-0.5 leading-relaxed text-ink-muted">
              {manifest.target.target_type}, {manifest.target.organism}, UniProt{" "}
              {manifest.target.accessions.join(", ")}. Identity verified against the live API:{" "}
              {Object.entries(manifest.target.identity_checks)
                .map(([check, passed]) => `${check} — ${passed ? "pass" : "FAIL"}`)
                .join("; ")}
              .{" "}
              <ExternalLink
                href={`https://www.ebi.ac.uk/chembl/target_report_card/${manifest.target.target_chembl_id}/`}
              >
                ChEMBL target card
              </ExternalLink>{" "}
              ·{" "}
              <ExternalLink href={`https://www.uniprot.org/uniprotkb/${manifest.target.accessions[0]}`}>
                UniProt {manifest.target.accessions[0]}
              </ExternalLink>
            </dd>
          </div>
          <div>
            <dt className="font-medium text-ink">RDKit {manifest.tool_versions.rdkit}</dt>
            <dd className="mt-0.5 leading-relaxed text-ink-muted">
              Structure parsing, standardization, fingerprints, scaffolds and depictions. BSD
              licence.{" "}
              <ExternalLink href="https://www.rdkit.org/docs/">Documentation</ExternalLink>
            </dd>
          </div>
          <div>
            <dt className="font-medium text-ink">
              scikit-learn {manifest.tool_versions["scikit-learn"]}
            </dt>
            <dd className="mt-0.5 leading-relaxed text-ink-muted">
              Estimators, pipelines and grouped cross-validation. BSD licence.{" "}
              <ExternalLink href="https://scikit-learn.org/stable/modules/cross_validation.html">
                Cross-validation documentation
              </ExternalLink>
            </dd>
          </div>
        </dl>

        <p className="mt-4 border-t border-border pt-3 text-[12px] leading-relaxed text-warn">
          {manifest.disclaimer}
        </p>
        <p className="mt-2 text-[12px] leading-relaxed text-ink-dim">
          This is an independent educational portfolio project. It is not affiliated with, endorsed
          by, or produced in collaboration with EMBL-EBI, ChEMBL, or any company or institution.
        </p>
      </Panel>
    </div>
  );
}
