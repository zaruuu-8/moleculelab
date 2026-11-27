/**
 * Overview — the first screen.
 *
 * Requirement: research question, dataset, primary finding and key limitation
 * must be legible within 10 seconds, and a reviewer must reach a real result
 * within two clicks. So the headline metric is on screen immediately, with the
 * baseline it beats and the limitation that qualifies it, rather than behind a
 * navigation step.
 */

import type { BundleSet } from "../lib/types";
import { fmt, fmtInt, fmtConcentration, releaseLabel } from "../lib/data";
import { Badge, ExternalLink, FigureCaption, Limitation, Mono, Panel, Stat } from "../components/ui";
import { BarChart, NoveltyErrorChart } from "../components/charts";

export function Overview({
  bundles,
  onNavigate,
}: {
  bundles: BundleSet;
  onNavigate: (view: string) => void;
}) {
  const { manifest, models, dataset } = bundles;
  const head = manifest.headline;
  const test = models.results.test;
  const contrast = models.leakage_contrast;
  const novelty = test.errors_by_novelty ?? [];
  const closest = novelty.find((b) => b.label === "near-duplicate");
  const furthest = novelty.find((b) => b.label === "very novel");

  return (
    <div className="space-y-5">
      {/* ---------- Hero ---------- */}
      <section className="rounded-lg border border-border bg-gradient-to-br from-surface via-surface to-surface-2 px-6 py-7">
        <div className="flex flex-wrap items-center gap-2">
          <Badge tone="accent" mono>
            {manifest.target.target_chembl_id}
          </Badge>
          <Badge mono>UniProt {manifest.target.accessions.join(", ")}</Badge>
          <Badge mono>{releaseLabel(manifest.source.database, manifest.source.release)}</Badge>
          <Badge tone="muted">Retrospective · educational</Badge>
        </div>

        <h1 className="mt-4 max-w-4xl text-[27px] font-semibold leading-tight tracking-tight text-ink sm:text-[32px]">
          How well do molecular fingerprints predict biochemical EGFR inhibition
          <span className="text-accent"> on scaffolds the model has never seen?</span>
        </h1>

        <p className="mt-3 max-w-3xl text-[14px] leading-relaxed text-ink-muted">
          {fmtInt(manifest.dataset_size.compounds_in_dataset)} compounds with exact,
          wild-type, single-protein IC50 measurements against{" "}
          {manifest.target.pref_name.toLowerCase()}, curated from{" "}
          {fmtInt(manifest.dataset_size.activity_records_downloaded)} ChEMBL activity records and
          split so that no Bemis–Murcko scaffold appears on both sides of the evaluation.
        </p>

        <dl className="mt-6 grid grid-cols-2 gap-x-6 gap-y-5 sm:grid-cols-3 lg:grid-cols-5">
          <Stat
            label="Held-out test MAE"
            value={fmt(head.test_mae_log_units, 3)}
            unit="log₁₀"
            tone="accent"
            size="lg"
            hint={`vs ${fmt(head.baseline_mae_log_units, 3)} for the median baseline`}
          />
          <Stat
            label="Test R²"
            value={fmt(head.test_r2, 3)}
            size="lg"
            hint={`Spearman ρ = ${fmt(head.test_spearman, 3)}`}
          />
          <Stat
            label="Test compounds"
            value={fmtInt(head.test_n)}
            size="lg"
            hint={`${fmtInt(models.split_label_distribution.train.n)} train · ${fmtInt(models.split_label_distribution.valid.n)} valid`}
          />
          <Stat
            label="Distinct scaffolds"
            value={fmtInt(manifest.dataset_size.distinct_scaffolds)}
            size="lg"
            hint="zero overlap between splits"
          />
          <Stat
            label="Selected model"
            value={head.selected_model.replace(/_/g, " ")}
            size="lg"
            hint={`chosen from ${models.selection.n_configurations} configurations`}
          />
        </dl>

        <div className="mt-6 flex flex-wrap gap-2">
          <button
            type="button"
            onClick={() => onNavigate("pipeline")}
            className="rounded border border-accent-dim bg-accent/15 px-4 py-2 text-[13px] font-medium text-accent-bright transition-colors hover:bg-accent/25"
          >
            Follow a record through the pipeline →
          </button>
          <button
            type="button"
            onClick={() => onNavigate("arena")}
            className="rounded border border-border-bright bg-surface-2 px-4 py-2 text-[13px] font-medium text-ink transition-colors hover:border-accent-dim hover:text-accent-bright"
          >
            See the held-out result
          </button>
          <button
            type="button"
            onClick={() => onNavigate("predict")}
            className="rounded border border-border-bright bg-surface-2 px-4 py-2 text-[13px] font-medium text-ink transition-colors hover:border-accent-dim hover:text-accent-bright"
          >
            Predict a molecule
          </button>
        </div>
      </section>

      {/* ---------- The key limitation, up front ---------- */}
      <Limitation title="The honest headline">
        <p>
          A single error figure hides the finding that matters. On held-out compounds that are
          near-duplicates of training chemistry the model is wrong by{" "}
          <strong className="text-ink">{fmt(closest?.mae, 2)} log units</strong> (n=
          {fmtInt(closest?.n)}); on genuinely novel scaffolds it is wrong by{" "}
          <strong className="text-ink">{fmt(furthest?.mae, 2)} log units</strong> (n=
          {fmtInt(furthest?.n)}) — roughly a{" "}
          {fmt(Math.pow(10, (furthest?.mae ?? 0) - (closest?.mae ?? 0)), 0)}× difference in IC50
          terms, with a systematic bias toward over-predicting potency. This model interpolates
          within known series far better than it extrapolates to new ones, and that is the
          property a drug-discovery team would actually need.
        </p>
      </Limitation>

      {/* ---------- Two headline charts ---------- */}
      <div className="grid gap-4 xl:grid-cols-2">
        <Panel
          title="Error grows as chemistry gets less familiar"
          subtitle="Held-out test MAE by maximum Tanimoto similarity to the training set. Bands were fixed before evaluation and never tuned."
        >
          <figure className="m-0">
            <div className="chart-scroll">
              <NoveltyErrorChart bins={novelty} width={560} height={290} />
            </div>
            <FigureCaption
              label="Figure 1"
              source={`artifacts/${models.run_id}/metrics.json → results.test.errors_by_novelty`}
            >
              Mean absolute error in log₁₀ pIC50 units on the {fmtInt(test.model.n)} held-out test
              compounds, grouped into five pre-specified novelty bands. Lower is better. Sample
              size is printed under each bar because the most novel band is also the smallest.
            </FigureCaption>
          </figure>
        </Panel>

        <Panel
          title="What a random split would have claimed"
          subtitle="Identical model family and features, evaluated on a random split instead of a scaffold split."
        >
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
                  {
                    label: "Median baseline",
                    value: test.dummy_median.mae,
                    n: test.dummy_median.n,
                    color: "var(--color-ink-dim)",
                  },
                ]}
                yLabel="Test MAE (log₁₀ units)"
                width={540}
                height={290}
              />
            </div>
            <FigureCaption
              label="Figure 2"
              source={`artifacts/${models.run_id}/metrics.json → leakage_contrast`}
            >
              The random split reports {fmt(contrast.mae_optimism_log_units, 3)} log units less
              error and {fmt(contrast.r2_optimism, 3)} more R² for the same model. That gap is not
              model quality — it is the benefit of having near-identical analogues of each test
              compound in training. Only the scaffold number estimates performance on new chemistry.
            </FigureCaption>
          </figure>
        </Panel>
      </div>

      {/* ---------- Dataset + what it is not ---------- */}
      <div className="grid gap-4 lg:grid-cols-[minmax(0,1fr)_minmax(0,1fr)]">
        <Panel
          title="The dataset, and what it cost to make it consistent"
          subtitle={`${releaseLabel(manifest.source.database, manifest.source.release)}, released ${manifest.source.release_date}`}
          actions={
            <button
              type="button"
              onClick={() => onNavigate("dataset")}
              className="rounded border border-border-bright px-2.5 py-1 text-[11.5px] text-ink-muted transition-colors hover:border-accent-dim hover:text-accent-bright"
            >
              Full funnel →
            </button>
          }
        >
          <dl className="grid grid-cols-2 gap-x-5 gap-y-4 sm:grid-cols-3">
            <Stat
              label="Records downloaded"
              value={fmtInt(manifest.dataset_size.activity_records_downloaded)}
              hint="matching server-side filters"
            />
            <Stat
              label="Measurements kept"
              value={fmtInt(manifest.dataset_size.measurements_curated)}
              hint="after the assay eligibility join"
            />
            <Stat
              label="Compounds"
              value={fmtInt(manifest.dataset_size.compounds_in_dataset)}
              tone="accent"
              hint="one label per structure"
            />
            <Stat
              label="Assays rejected"
              value={fmtInt(
                dataset.assay_eligibility.assays_total - dataset.assay_eligibility.assays_eligible,
              )}
              hint={`of ${fmtInt(dataset.assay_eligibility.assays_total)} total`}
            />
            <Stat
              label="Discordant, excluded"
              value={fmtInt(manifest.dataset_size.compounds_excluded_discordant)}
              hint={`replicate spread > ${dataset.replicate_summary.discordance_threshold} log units`}
            />
            <Stat
              label="pIC50 range"
              value={`${fmt(dataset.pic50_summary.min, 1)}–${fmt(dataset.pic50_summary.max, 1)}`}
              hint={`median ${fmt(dataset.pic50_summary.median, 2)} (${fmtConcentration(
                Math.pow(10, 9 - dataset.pic50_summary.median),
              )})`}
            />
          </dl>

          <div className="mt-4 space-y-2 border-t border-border pt-3 text-[12.5px] leading-relaxed text-ink-muted">
            <p>
              <strong className="text-ink">The single most important filter.</strong> ChEMBL's
              <Mono> assay_type=B</Mono> label does not mean biochemical:{" "}
              {fmtInt(dataset.assay_eligibility.rejection_counts["non-biochemical assay format"] ?? 0)}{" "}
              assays for this target are tagged binding yet have a cell-based or unspecified
              <Mono> bao_format</Mono>. Another{" "}
              {fmtInt(dataset.assay_eligibility.rejection_counts["mutant protein variant"] ?? 0)}{" "}
              measure mutant EGFR. Both are excluded.
            </p>
          </div>
        </Panel>

        <Panel title="What this is not" subtitle="Scope boundaries, stated before anyone asks.">
          <ul className="space-y-2 text-[12.5px] leading-relaxed text-ink-muted">
            {[
              "Not cellular potency. The endpoint is a purified single-protein assay; cellular IC50 additionally depends on permeability, efflux and intracellular ATP.",
              "Not selectivity. Nothing here measures activity at any other kinase.",
              "Not ADMET, safety or efficacy. No pharmacokinetics, toxicity or clinical endpoint is modelled.",
              "Not a design tool. There is no generative chemistry, no candidate ranking and no optimisation.",
              "Not prospective. Every number is retrospective, on data published before the model existed.",
            ].map((item) => (
              <li key={item} className="flex gap-2">
                <span className="mt-[7px] h-1 w-1 shrink-0 rounded-full bg-ink-dim" aria-hidden="true" />
                <span>{item}</span>
              </li>
            ))}
          </ul>

          <div className="mt-4 border-t border-border pt-3">
            <p className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">
              Also worth knowing
            </p>
            <p className="mt-1.5 text-[12.5px] leading-relaxed text-ink-muted">
              Censored measurements ({`>`} or {`<`}) were excluded rather than coerced to their
              bound. Because censoring happens almost exclusively at the weak end, the dataset is
              enriched for measurable, more potent chemistry — so the model is better calibrated on
              actives than on inactives and must not be used to reject weak compounds.
            </p>
          </div>
        </Panel>
      </div>

      {/* ---------- Provenance strip ---------- */}
      <Panel title="Methods & provenance" subtitle="Everything on this page traces to one run.">
        <div className="grid gap-x-6 gap-y-3 text-[12px] sm:grid-cols-2 lg:grid-cols-3">
          <ProvenanceRow label="Training run" value={manifest.training_run_id} mono />
          <ProvenanceRow label="Curation run" value={manifest.curation_run_id} mono />
          <ProvenanceRow label="Source release" value={`${releaseLabel(manifest.source.database, manifest.source.release)} (${manifest.source.release_date})`} />
          <ProvenanceRow label="Retrieved" value={manifest.source.retrieved_utc} mono />
          <ProvenanceRow label="Activities SHA-256" value={`${manifest.source.snapshot_digests.activities_sha256.slice(0, 24)}…`} mono />
          <ProvenanceRow label="Endpoint" value={manifest.endpoint.label} />
          <ProvenanceRow
            label="Fingerprint"
            value={`Morgan r=${manifest.feature_spec.radius}, ${manifest.feature_spec.n_bits} bits, chirality ${manifest.feature_spec.include_chirality ? "on" : "off"}`}
          />
          <ProvenanceRow label="RDKit" value={manifest.tool_versions.rdkit} mono />
          <ProvenanceRow label="scikit-learn" value={manifest.tool_versions["scikit-learn"]} mono />
        </div>

        <p className="mt-4 border-t border-border pt-3 text-[12px] leading-relaxed text-ink-dim">
          {manifest.source.citation} Data licensed {manifest.source.license}.{" "}
          <ExternalLink href="https://www.ebi.ac.uk/chembl/">ChEMBL</ExternalLink>{" "}
          ·{" "}
          <ExternalLink href={`https://www.uniprot.org/uniprotkb/${manifest.target.accessions[0]}`}>
            UniProt {manifest.target.accessions[0]}
          </ExternalLink>
        </p>
        <p className="mt-2 text-[12px] leading-relaxed text-warn">{manifest.disclaimer}</p>
      </Panel>
    </div>
  );
}

function ProvenanceRow({
  label,
  value,
  mono = false,
}: {
  label: string;
  value: string;
  mono?: boolean;
}) {
  return (
    <div>
      <dt className="text-[10.5px] font-medium uppercase tracking-wider text-ink-dim">{label}</dt>
      <dd className={`mt-0.5 break-all text-ink-muted ${mono ? "font-mono text-[11.5px]" : "text-[12px]"}`}>
        {value}
      </dd>
    </div>
  );
}
