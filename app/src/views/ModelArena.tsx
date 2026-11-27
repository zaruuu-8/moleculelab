/**
 * Model Arena: selection table, held-out scatter, residuals, novelty-binned
 * error, conformal coverage, the split overlap audit and the model card.
 *
 * Validation and test are kept behind an explicit switch rather than shown
 * side by side by default, because the test column is the one that must not be
 * casually optimised against and the UI should reflect that discipline.
 */

import { useMemo, useState } from "react";
import type { BundleSet, CVResultRow } from "../lib/types";
import { fmt, fmtInt, fmtPct, noveltyColor, splitColor } from "../lib/data";
import {
  Badge,
  ExternalLink,
  FigureCaption,
  Limitation,
  Mono,
  Panel,
  Segmented,
  Stat,
} from "../components/ui";
import { BarChart, NoveltyErrorChart, ResidualChart, ScatterPlot } from "../components/charts";

export function ModelArena({ bundles }: { bundles: BundleSet }) {
  const { models, predictions, manifest } = bundles;
  const [split, setSplit] = useState<"valid" | "test">("test");
  const [colorBy, setColorBy] = useState<"novelty" | "split">("novelty");

  const result = models.results[split];
  const contrast = models.leakage_contrast;
  const novelty = result.errors_by_novelty ?? [];
  const bootstrap = result.bootstrap;

  const points = useMemo(
    () =>
      predictions.predictions
        .filter((row) => row.split === split)
        .map((row) => ({
          x: row.measured_pic50,
          y: row.predicted_pic50,
          color:
            colorBy === "novelty" ? noveltyColor(row.novelty_bin) : splitColor(row.split),
          label: row.molecule_chembl_id,
          group: row.scaffold,
        })),
    [predictions.predictions, split, colorBy],
  );

  const legend = useMemo(() => {
    if (colorBy === "split") {
      return [{ label: split, color: splitColor(split) }];
    }
    return novelty
      .filter((bin) => bin.n > 0)
      .map((bin) => ({
        label: `${bin.label} (n=${bin.n})`,
        color: noveltyColor(bin.label),
      }));
  }, [colorBy, novelty, split]);

  const bestPerModel = Object.entries(models.selection.best_per_model).sort(
    (a, b) => a[1].mean_mae - b[1].mean_mae,
  );

  return (
    <div className="space-y-5">
      {/* ---------- Headline numbers ---------- */}
      <Panel
        title="Performance"
        subtitle={`Selected model: ${models.selected_model.replace(/_/g, " ")} ${JSON.stringify(models.selected_params)}. Selection used scaffold-grouped CV on the training split only.`}
        actions={
          <Segmented
            label="Which held-out split to show"
            value={split}
            onChange={setSplit}
            options={[
              { value: "test", label: "Test (final)", hint: "Evaluated once, after selection" },
              { value: "valid", label: "Validation", hint: "Used for selection and conformal calibration" },
            ]}
          />
        }
      >
        {split === "valid" && (
          <div className="mb-4 rounded-md border border-border-bright bg-surface-2/60 px-4 py-2.5">
            <p className="text-[12.5px] leading-relaxed text-ink-muted">
              <strong className="text-ink">Reading the validation column.</strong> This split was
              used to pick the model and to calibrate the prediction intervals, so its numbers are
              mildly optimistic by construction. The test column is the one to quote.
            </p>
          </div>
        )}

        <dl className="grid grid-cols-2 gap-x-5 gap-y-4 sm:grid-cols-3 lg:grid-cols-6">
          <Stat
            label="MAE"
            value={fmt(result.model.mae, 3)}
            unit="log₁₀"
            tone="accent"
            size="lg"
            hint={
              bootstrap?.available && bootstrap.mae
                ? `95% CI ${fmt(bootstrap.mae.low, 3)}–${fmt(bootstrap.mae.high, 3)}`
                : undefined
            }
          />
          <Stat
            label="RMSE"
            value={fmt(result.model.rmse, 3)}
            unit="log₁₀"
            size="lg"
            hint={
              bootstrap?.available && bootstrap.rmse
                ? `95% CI ${fmt(bootstrap.rmse.low, 3)}–${fmt(bootstrap.rmse.high, 3)}`
                : undefined
            }
          />
          <Stat
            label="R²"
            value={fmt(result.model.r2, 3)}
            size="lg"
            hint={
              bootstrap?.available && bootstrap.r2
                ? `95% CI ${fmt(bootstrap.r2.low, 3)}–${fmt(bootstrap.r2.high, 3)}`
                : undefined
            }
          />
          {/*
            Labelled "Rank correlation", not "Spearman ρ": the label is
            uppercased in CSS, and an uppercased ρ is Ρ — visually identical to
            a Latin P, so the tile reads as "SPEARMAN P". The symbol lives in
            the hint, where it is not transformed.
          */}
          <Stat
            label="Rank correlation"
            value={fmt(result.model.spearman, 3)}
            size="lg"
            hint="Spearman ρ"
          />
          <Stat
            label="Bias"
            value={`${result.model.bias > 0 ? "+" : ""}${fmt(result.model.bias, 3)}`}
            unit="log₁₀"
            size="lg"
            tone={Math.abs(result.model.bias) > 0.1 ? "warn" : "default"}
            hint={result.model.bias > 0 ? "over-predicts potency" : "under-predicts potency"}
          />
          <Stat label="Compounds" value={fmtInt(result.model.n)} size="lg" hint="held out entirely" />
        </dl>

        <div className="mt-4 rounded-md border border-border bg-surface-2/50 px-4 py-3">
          <p className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">
            Against the trivial baseline
          </p>
          <p className="mt-1.5 text-[12.5px] leading-relaxed text-ink-muted">
            {result.vs_baseline.interpretation}
          </p>
          <div className="mt-2.5 flex flex-wrap items-center gap-2">
            {result.vs_baseline.beats_baseline ? (
              <Badge tone="good">beats baseline</Badge>
            ) : (
              <Badge tone="danger">does not beat baseline</Badge>
            )}
            <Badge mono>
              MAE −{fmt(result.vs_baseline.mae_reduction_log_units, 3)} log units
            </Badge>
            <Badge mono>
              {fmtPct(result.vs_baseline.mae_relative_reduction, 1)} relative reduction
            </Badge>
            <Badge mono>
              {fmtPct(result.residuals["fraction_within_1.0_log"], 1)} within 1 log unit
            </Badge>
          </div>
        </div>

        {bootstrap?.available && (
          <p className="mt-3 text-[12px] leading-relaxed text-ink-dim">
            Intervals come from {fmtInt(bootstrap.n_resamples)} bootstrap resamples over{" "}
            {fmtInt(bootstrap.n_groups)} scaffold groups rather than individual compounds, because
            errors within one analogue series are correlated — 50 analogues of one scaffold do not
            carry 50 independent pieces of evidence.
          </p>
        )}
      </Panel>

      {/* ---------- Scatter + residuals ---------- */}
      <div className="grid gap-4 xl:grid-cols-[minmax(0,1.15fr)_minmax(0,1fr)]">
        <Panel
          title="Predicted vs measured"
          subtitle={`${split === "test" ? "Final held-out test" : "Validation"} compounds. Axes share one scale so the identity line is at 45°.`}
          actions={
            <Segmented
              label="Point colour encoding"
              value={colorBy}
              onChange={setColorBy}
              options={[
                { value: "novelty", label: "By novelty" },
                { value: "split", label: "Single colour" },
              ]}
            />
          }
        >
          <figure className="m-0">
            <div className="chart-scroll">
              <ScatterPlot
                points={points}
                xLabel={predictions.axis_labels.x}
                yLabel={predictions.axis_labels.y}
                width={580}
                height={470}
                errorBand={models.conformal.half_width}
                colorLegend={legend}
              />
            </div>
            <FigureCaption
              label="Figure 7"
              source={`artifacts/${models.run_id}/predictions.csv (split = ${split})`}
            >
              Each point is one compound. The dashed diagonal is perfect prediction; the shaded
              band is the ±{fmt(models.conformal.half_width, 2)} log-unit conformal interval. Points
              are coloured by maximum Tanimoto similarity to the training set, which makes the
              pattern visible directly: the most novel compounds sit furthest from the diagonal and
              predominantly above it, meaning predicted more potent than measured.
            </FigureCaption>
          </figure>
        </Panel>

        <div className="space-y-4">
          <Panel
            title="Residual distribution"
            subtitle="Predicted minus measured. A centred, symmetric distribution means no systematic offset."
          >
            <figure className="m-0">
              <div className="chart-scroll">
                <ResidualChart
                  counts={result.residuals.histogram.counts}
                  binEdges={result.residuals.histogram.bin_edges}
                  width={540}
                  height={230}
                />
              </div>
              <FigureCaption label="Figure 8" source={`artifacts/${models.run_id}/metrics.json`}>
                Mean {fmt(result.residuals.mean, 3)}, SD {fmt(result.residuals.std, 3)}, skew{" "}
                {fmt(result.residuals.skew, 3)}. Median absolute error{" "}
                {fmt(result.model.median_abs_error, 3)} log units;{" "}
                {fmtPct(result.residuals["fraction_within_0.5_log"], 1)} of compounds fall within
                0.5 log units and {fmtPct(result.residuals["fraction_within_1.0_log"], 1)} within
                1.0. The 1st–99th percentile range is {fmt(result.residuals.percentiles["1"], 2)} to{" "}
                {fmt(result.residuals.percentiles["99"], 2)}.
              </FigureCaption>
            </figure>
          </Panel>

          <Panel
            title="Error by novelty"
            subtitle="The empirical applicability domain: measured error as a function of distance from training chemistry."
          >
            <figure className="m-0">
              <div className="chart-scroll">
                <NoveltyErrorChart bins={novelty} width={540} height={270} />
              </div>
              <FigureCaption label="Figure 9" source={`artifacts/${models.run_id}/metrics.json`}>
                Bands were fixed in configuration before any evaluation and were never tuned.
                Bars show MAE; the bias per band is in the table below and is the more troubling
                number, because it is positive for novel chemistry.
              </FigureCaption>
            </figure>

            <div className="chart-scroll mt-3">
              <table className="w-full min-w-[420px] border-collapse text-[12px]">
                <caption className="sr-only">
                  Test error and bias by novelty band, with sample sizes.
                </caption>
                <thead>
                  <tr className="border-b border-border text-left text-[10.5px] uppercase tracking-wider text-ink-dim">
                    <th scope="col" className="py-1.5 pr-3 font-medium">Band</th>
                    <th scope="col" className="py-1.5 pr-3 font-medium">Tanimoto</th>
                    <th scope="col" className="py-1.5 pr-3 text-right font-medium">n</th>
                    <th scope="col" className="py-1.5 pr-3 text-right font-medium">MAE</th>
                    <th scope="col" className="py-1.5 text-right font-medium">Bias</th>
                  </tr>
                </thead>
                <tbody>
                  {novelty.map((bin) => (
                    <tr key={bin.label} className="border-b border-border/60">
                      <td className="py-1.5 pr-3">
                        <span className="flex items-center gap-1.5">
                          <span
                            className="inline-block h-2 w-2 rounded-full"
                            style={{ background: noveltyColor(bin.label) }}
                            aria-hidden="true"
                          />
                          {bin.label}
                        </span>
                      </td>
                      <td className="py-1.5 pr-3 font-mono text-[11px] text-ink-dim">
                        {fmt(bin.bin_low, 2)}–{fmt(bin.bin_high, 2)}
                      </td>
                      <td className="tabular py-1.5 pr-3 text-right font-mono text-ink-muted">
                        {fmtInt(bin.n)}
                      </td>
                      <td className="tabular py-1.5 pr-3 text-right font-mono text-ink">
                        {bin.mae !== undefined ? fmt(bin.mae, 3) : "—"}
                      </td>
                      <td
                        className="tabular py-1.5 text-right font-mono"
                        style={{
                          color:
                            bin.bias !== undefined && Math.abs(bin.bias) > 0.25
                              ? "var(--color-warn)"
                              : "var(--color-ink-muted)",
                        }}
                      >
                        {bin.bias !== undefined
                          ? `${bin.bias > 0 ? "+" : ""}${fmt(bin.bias, 3)}`
                          : bin.note ?? "—"}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </Panel>
        </div>
      </div>

      {/* ---------- Why scaffold generalisation is harder ---------- */}
      <Panel
        title="Why scaffold generalisation is harder"
        subtitle="The same model and features, evaluated under two different splitting rules."
      >
        <div className="grid gap-5 lg:grid-cols-[minmax(0,1fr)_minmax(0,1.1fr)]">
          <figure className="m-0">
            <div className="chart-scroll">
              <BarChart
                data={[
                  {
                    label: "Random split",
                    value: contrast.random_split_test.mae,
                    n: contrast.random_split_test.n,
                    color: "var(--color-warn)",
                  },
                  {
                    label: "Scaffold split",
                    value: contrast.scaffold_split_test.mae,
                    n: contrast.scaffold_split_test.n,
                    color: "var(--color-accent)",
                  },
                ]}
                yLabel="Test MAE (log₁₀ units)"
                width={420}
                height={260}
                reference={{
                  value: models.results.test.dummy_median.mae,
                  label: "median baseline",
                }}
              />
            </div>
            <FigureCaption label="Figure 10" source={`artifacts/${models.run_id}/metrics.json → leakage_contrast`}>
              Random split R² {fmt(contrast.random_split_test.r2, 3)} versus scaffold split{" "}
              {fmt(contrast.scaffold_split_test.r2, 3)}.
            </FigureCaption>
          </figure>

          <div className="space-y-3">
            <p className="text-[13px] leading-relaxed text-ink-muted">
              {contrast.interpretation}
            </p>

            <div className="rounded-md border border-border bg-surface-2/50 px-4 py-3">
              <p className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">
                How far apart the splits actually are
              </p>
              <dl className="mt-2 space-y-1.5">
                {(["valid", "test"] as const).map((name) => {
                  const profile = models.split_chemical_distance[name];
                  if (!profile) return null;
                  return (
                    <div key={name} className="flex flex-wrap items-baseline justify-between gap-2">
                      <dt className="text-[12px] text-ink-muted">
                        <span style={{ color: splitColor(name) }}>{name}</span> → nearest training
                        compound
                      </dt>
                      <dd className="tabular font-mono text-[11.5px] text-ink">
                        median {fmt(profile.median_max_tanimoto, 3)} · p10{" "}
                        {fmt(profile.p10_max_tanimoto, 3)} ·{" "}
                        {fmtPct(profile["fraction_below_0.40"], 1)} below 0.40
                      </dd>
                    </div>
                  );
                })}
              </dl>
              <p className="mt-2 text-[11.5px] leading-relaxed text-ink-dim">
                These numbers verify the split did what it claims: the held-out compounds really
                are chemically distant, rather than the label "scaffold split" being taken on trust.
              </p>
            </div>

            <Limitation title="What R² is doing here">
              <p>
                R² is measured against the variance of each split's own labels. A scaffold-split
                test set can have a narrower potency range than training, which shrinks the
                denominator and lowers R² even when absolute errors are unchanged. That is why MAE
                and RMSE in log units are the primary numbers here and R² is reported alongside
                rather than as the headline.
              </p>
            </Limitation>
          </div>
        </div>
      </Panel>

      {/* ---------- Selection table ---------- */}
      <Panel
        title="Model selection"
        subtitle={`${models.selection.n_configurations} configurations scored by ${models.selection.metric} over ${models.selection.n_folds} scaffold-grouped folds. ${models.selection.note}`}
      >
        <div className="chart-scroll">
          <table className="w-full min-w-[760px] border-collapse text-[12px]">
            <caption className="sr-only">
              Best cross-validated result for each model family, sorted by mean MAE.
            </caption>
            <thead>
              <tr className="border-b border-border text-left text-[10.5px] uppercase tracking-wider text-ink-dim">
                <th scope="col" className="py-2 pr-3 font-medium">Model</th>
                <th scope="col" className="py-2 pr-3 text-right font-medium">CV MAE</th>
                <th scope="col" className="py-2 pr-3 text-right font-medium">± SD</th>
                <th scope="col" className="py-2 pr-3 text-right font-medium">CV RMSE</th>
                <th scope="col" className="py-2 pr-3 text-right font-medium">CV R²</th>
                <th scope="col" className="py-2 pr-3 font-medium">Best parameters</th>
                <th scope="col" className="py-2 font-medium"></th>
              </tr>
            </thead>
            <tbody>
              {bestPerModel.map(([name, row]) => (
                <ModelRow
                  key={name}
                  name={name}
                  row={row}
                  selected={name === models.selected_model}
                  description={models.model_descriptions[name]}
                />
              ))}
            </tbody>
          </table>
        </div>

        <p className="mt-3 text-[12px] leading-relaxed text-ink-dim">
          Selection was on MAE rather than R² because MAE is on the scale of the quantity ("wrong
          by X log units"), is robust to the handful of extreme-potency compounds, and does not
          shift when a fold's label variance changes. The median dummy is scored and reported but
          is never selectable — it is the reference point, not a candidate.
        </p>
      </Panel>

      {/* ---------- Conformal coverage ---------- */}
      <Panel
        title="Prediction intervals and where they fail"
        subtitle={`Split-conformal intervals calibrated on ${fmtInt(models.conformal.n_calibration)} validation compounds, targeting ${fmtPct(models.conformal.nominal_coverage, 0)} coverage.`}
      >
        <dl className="grid grid-cols-2 gap-x-5 gap-y-4 sm:grid-cols-4">
          <Stat
            label="Interval half-width"
            value={`±${fmt(models.conformal.half_width, 3)}`}
            unit="log₁₀"
            hint={`a ${fmt(Math.pow(10, 2 * models.conformal.half_width), 0)}× window in IC50 terms`}
          />
          <Stat label="Nominal coverage" value={fmtPct(models.conformal.nominal_coverage, 0)} />
          <Stat
            label="Measured coverage"
            value={fmtPct(models.conformal.empirical_coverage_overall, 1)}
            tone="accent"
            hint="on the test split"
          />
          <Stat label="Calibration set" value={fmtInt(models.conformal.n_calibration)} hint="validation compounds" />
        </dl>

        <div className="chart-scroll mt-4">
          <table className="w-full min-w-[520px] border-collapse text-[12px]">
            <caption className="sr-only">
              Measured conformal coverage by novelty band, against the nominal target.
            </caption>
            <thead>
              <tr className="border-b border-border text-left text-[10.5px] uppercase tracking-wider text-ink-dim">
                <th scope="col" className="py-1.5 pr-3 font-medium">Novelty band</th>
                <th scope="col" className="py-1.5 pr-3 text-right font-medium">n</th>
                <th scope="col" className="py-1.5 pr-3 text-right font-medium">Measured coverage</th>
                <th scope="col" className="py-1.5 pr-3 text-right font-medium">Target</th>
                <th scope="col" className="py-1.5 font-medium">Holds?</th>
              </tr>
            </thead>
            <tbody>
              {models.conformal.coverage_by_bin.map((row) => (
                <tr key={row.label} className="border-b border-border/60">
                  <td className="py-1.5 pr-3">
                    <span className="flex items-center gap-1.5">
                      <span
                        className="inline-block h-2 w-2 rounded-full"
                        style={{ background: noveltyColor(row.label) }}
                        aria-hidden="true"
                      />
                      {row.label}
                    </span>
                  </td>
                  <td className="tabular py-1.5 pr-3 text-right font-mono text-ink-muted">
                    {fmtInt(row.n)}
                  </td>
                  <td className="tabular py-1.5 pr-3 text-right font-mono text-ink">
                    {row.empirical_coverage !== undefined ? fmtPct(row.empirical_coverage, 1) : "—"}
                  </td>
                  <td className="tabular py-1.5 pr-3 text-right font-mono text-ink-dim">
                    {fmtPct(models.conformal.nominal_coverage, 0)}
                  </td>
                  <td className="py-1.5">
                    {row.meets_nominal === undefined ? (
                      <span className="text-[11px] text-ink-dim">{row.note ?? "—"}</span>
                    ) : row.meets_nominal ? (
                      <Badge tone="good">yes</Badge>
                    ) : (
                      <Badge tone="warn">under-covers</Badge>
                    )}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>

        <Limitation title="The assumption these intervals rest on">
          <p>
            {models.conformal.assumption} The table above is that failure, measured rather than
            asserted: coverage reaches{" "}
            {fmtPct(
              models.conformal.coverage_by_bin.find((r) => r.label === "near-duplicate")
                ?.empirical_coverage,
              1,
            )}{" "}
            on near-duplicate chemistry but only{" "}
            {fmtPct(
              models.conformal.coverage_by_bin.find((r) => r.label === "very novel")
                ?.empirical_coverage,
              1,
            )}{" "}
            on genuinely novel scaffolds. Quoting the single overall figure of{" "}
            {fmtPct(models.conformal.empirical_coverage_overall, 1)} would average a band that works
            with one that does not, so the interval is never shown without its band.
          </p>
        </Limitation>
      </Panel>

      {/* ---------- Model card ---------- */}
      <Panel title="Model card" subtitle="Intended use, inputs, training data, evaluation and limits.">
        <div className="grid gap-5 lg:grid-cols-2">
          <dl className="space-y-3 text-[12.5px]">
            <CardRow label="Model">
              {models.selected_model.replace(/_/g, " ")},{" "}
              <Mono>{JSON.stringify(models.selected_params)}</Mono>
            </CardRow>
            <CardRow label="Task">
              Single-task regression of pIC50 (log₁₀) for biochemical inhibition of wild-type human{" "}
              {manifest.target.pref_name} ({manifest.target.target_chembl_id} /{" "}
              {manifest.target.accessions.join(", ")}).
            </CardRow>
            <CardRow label="Input">
              One standardized SMILES, encoded as a Morgan fingerprint (radius{" "}
              {String(manifest.feature_spec.radius)}, {String(manifest.feature_spec.n_bits)} bits,
              chirality {manifest.feature_spec.include_chirality ? "included" : "excluded"}).
            </CardRow>
            <CardRow label="Training data">
              {fmtInt(models.split_label_distribution.train.n)} compounds from{" "}
              {manifest.source.database} {manifest.source.release}; exact IC50 in nM, assay
              confidence 9 (direct single protein), <Mono>bao_format BAO_0000357</Mono>, wild type
              only, replicates aggregated by median.
            </CardRow>
            <CardRow label="Evaluation">
              Bemis–Murcko scaffold-grouped split with zero scaffold overlap. Test MAE{" "}
              {fmt(models.results.test.model.mae, 3)} log units, R²{" "}
              {fmt(models.results.test.model.r2, 3)}, Spearman{" "}
              {fmt(models.results.test.model.spearman, 3)} on{" "}
              {fmtInt(models.results.test.model.n)} compounds.
            </CardRow>
            <CardRow label="Determinism">
              One identical standardized SMILES yields the same prediction to within 1e−9. Seeds,
              tool versions and data hashes are recorded in the run manifest.
            </CardRow>
          </dl>

          <div className="space-y-3">
            <div className="rounded-md border border-warn-dim bg-warn/[0.06] px-4 py-3">
              <p className="text-[11px] font-semibold uppercase tracking-wider text-warn">
                Out-of-domain restrictions
              </p>
              <ul className="mt-2 space-y-1.5 text-[12.5px] leading-relaxed text-ink-muted">
                {[
                  `Do not use below Tanimoto ${fmt(0.4, 2)} to the training set: measured MAE in that band is ${fmt(novelty.find((b) => b.label === "very novel")?.mae, 2)} log units with a positive bias.`,
                  "Do not apply to mutant EGFR. Mutant measurements were deliberately excluded; a compound potent on L858R or T790M may be weak on wild type.",
                  "Do not read as cellular potency. The endpoint is purified single protein.",
                  "Do not use to reject weak compounds. Censored measurements were excluded, so inactive chemistry is systematically under-represented.",
                  "Do not apply outside the whitelisted element set or above the heavy-atom limit; the API refuses such inputs rather than extrapolating.",
                ].map((item) => (
                  <li key={item} className="flex gap-2">
                    <span className="mt-[7px] h-1 w-1 shrink-0 rounded-full bg-warn" aria-hidden="true" />
                    <span>{item}</span>
                  </li>
                ))}
              </ul>
            </div>

            <div className="rounded-md border border-border bg-surface-2/50 px-4 py-3">
              <p className="text-[11px] font-semibold uppercase tracking-wider text-ink-dim">
                Known assumptions
              </p>
              <ul className="mt-2 space-y-1.5 text-[12.5px] leading-relaxed text-ink-muted">
                {[
                  "Inter-laboratory IC50 values for one target are treated as comparable once assay format, target confidence and mutation status are matched. Residual variability remains and is visible in the replicate-spread distribution.",
                  "Tautomer canonicalization is not applied, so two tautomeric registrations of one compound may remain distinct rows.",
                  "Folded fingerprint bits are many-to-one hashes of substructure environments; no individual bit is interpreted as a chemical group or a mechanism.",
                ].map((item) => (
                  <li key={item} className="flex gap-2">
                    <span className="mt-[7px] h-1 w-1 shrink-0 rounded-full bg-ink-dim" aria-hidden="true" />
                    <span>{item}</span>
                  </li>
                ))}
              </ul>
            </div>

            <p className="text-[12px] leading-relaxed text-ink-dim">
              Full reasoning for every choice above is in{" "}
              <Mono>DECISIONS.md</Mono>. Source records:{" "}
              <ExternalLink href="https://www.ebi.ac.uk/chembl/">ChEMBL</ExternalLink>.
            </p>
          </div>
        </div>
      </Panel>
    </div>
  );
}

function ModelRow({
  name,
  row,
  selected,
  description,
}: {
  name: string;
  row: CVResultRow;
  selected: boolean;
  description?: string;
}) {
  const [open, setOpen] = useState(false);
  const isDummy = name === "dummy_median";
  return (
    <>
      <tr
        className={`border-b border-border/60 ${selected ? "bg-accent/[0.07]" : ""}`}
      >
        <td className="py-2 pr-3">
          <span className="flex flex-wrap items-center gap-1.5">
            <span className={`font-medium ${selected ? "text-accent-bright" : "text-ink"}`}>
              {name.replace(/_/g, " ")}
            </span>
            {selected && <Badge tone="accent">selected</Badge>}
            {isDummy && <Badge tone="muted">baseline</Badge>}
          </span>
        </td>
        <td className="tabular py-2 pr-3 text-right font-mono text-ink">{fmt(row.mean_mae, 4)}</td>
        <td className="tabular py-2 pr-3 text-right font-mono text-ink-dim">{fmt(row.std_mae, 4)}</td>
        <td className="tabular py-2 pr-3 text-right font-mono text-ink-muted">{fmt(row.mean_rmse, 4)}</td>
        <td className="tabular py-2 pr-3 text-right font-mono text-ink-muted">{fmt(row.mean_r2, 4)}</td>
        <td className="py-2 pr-3 font-mono text-[11px] text-ink-dim">
          {Object.keys(row.params).length ? JSON.stringify(row.params) : "—"}
        </td>
        <td className="py-2">
          <button
            type="button"
            onClick={() => setOpen((value) => !value)}
            aria-expanded={open}
            className="rounded border border-border px-2 py-0.5 text-[11px] text-ink-dim transition-colors hover:border-accent-dim hover:text-accent-bright"
          >
            {open ? "Hide" : "Folds"}
          </button>
        </td>
      </tr>
      {open && (
        <tr className="border-b border-border/60 bg-surface-2/40">
          <td colSpan={7} className="px-3 py-2.5">
            {description && (
              <p className="mb-2 text-[12px] leading-relaxed text-ink-muted">{description}</p>
            )}
            <p className="tabular font-mono text-[11.5px] text-ink-dim">
              Per-fold MAE ({row.n_folds} scaffold-grouped folds):{" "}
              {row.fold_mae.map((value) => fmt(value, 4)).join(" · ")}
            </p>
            <p className="mt-1 text-[11.5px] text-ink-dim">
              Fold-to-fold spread of {fmt(row.std_mae, 4)} log units reflects how differently the
              model behaves on different scaffold families — a large spread means the headline CV
              number hides substantial variation.
            </p>
          </td>
        </tr>
      )}
    </>
  );
}

function CardRow({ label, children }: { label: string; children: React.ReactNode }) {
  return (
    <div>
      <dt className="text-[10.5px] font-medium uppercase tracking-wider text-ink-dim">{label}</dt>
      <dd className="mt-0.5 leading-relaxed text-ink-muted">{children}</dd>
    </div>
  );
}
