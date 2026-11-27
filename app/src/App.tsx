/**
 * Application shell: loading, error and navigation.
 *
 * Navigation is URL-hash based so a reviewer can link directly to a view, and
 * every view is reachable in one click from the header — which is what makes
 * "a real result within two clicks" achievable.
 */

import { useCallback, useEffect, useState } from "react";
import type { BundleSet } from "./lib/types";
import { loadBundles, fmt, fmtInt, releaseLabel } from "./lib/data";
import { ErrorState, Loading, Mono } from "./components/ui";
import { PipelineGraph } from "./components/PipelineGraph";
import { Overview } from "./views/Overview";
import { DatasetExplorer } from "./views/DatasetExplorer";
import { ModelArena } from "./views/ModelArena";
import { PredictionLab } from "./views/PredictionLab";
import { Evidence } from "./views/Evidence";
import { Panel } from "./components/ui";

type ViewId = "overview" | "pipeline" | "dataset" | "arena" | "predict" | "evidence";

const VIEWS: { id: ViewId; label: string; description: string }[] = [
  { id: "overview", label: "Overview", description: "Question, headline result and limitation" },
  { id: "pipeline", label: "Pipeline Studio", description: "The workflow graph with real counts" },
  { id: "dataset", label: "Dataset", description: "Records, funnel, distributions, molecules" },
  { id: "arena", label: "Model Arena", description: "Selection, held-out results, model card" },
  { id: "predict", label: "Prediction Lab", description: "Live inference with analogue evidence" },
  { id: "evidence", label: "Evidence", description: "Exports, provenance, reproduction" },
];

/** Pipeline node detail views map onto these top-level views. */
const DETAIL_TO_VIEW: Record<string, ViewId> = {
  dataset: "dataset",
  funnel: "dataset",
  molecules: "dataset",
  scaffolds: "dataset",
  splits: "arena",
  arena: "arena",
  predict: "predict",
};

function viewFromHash(): ViewId {
  const hash = window.location.hash.replace("#", "");
  return VIEWS.some((view) => view.id === hash) ? (hash as ViewId) : "overview";
}

export default function App() {
  const [bundles, setBundles] = useState<BundleSet | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [view, setView] = useState<ViewId>(viewFromHash);

  const load = useCallback(() => {
    setError(null);
    setBundles(null);
    loadBundles()
      .then(setBundles)
      .catch((caught: unknown) =>
        setError(caught instanceof Error ? caught.message : String(caught)),
      );
  }, []);

  useEffect(load, [load]);

  useEffect(() => {
    const onHashChange = () => setView(viewFromHash());
    window.addEventListener("hashchange", onHashChange);
    return () => window.removeEventListener("hashchange", onHashChange);
  }, []);

  const navigate = useCallback((next: string) => {
    const target = (DETAIL_TO_VIEW[next] ?? next) as ViewId;
    if (!VIEWS.some((entry) => entry.id === target)) return;
    window.location.hash = target;
    setView(target);
    window.scrollTo({ top: 0, behavior: "smooth" });
  }, []);

  return (
    <div className="relative z-10 min-h-screen">
      <a href="#main" className="skip-link">
        Skip to main content
      </a>

      <Header view={view} onNavigate={navigate} bundles={bundles} />

      <main id="main" className="mx-auto max-w-[1440px] px-4 py-5 sm:px-6">
        {error && (
          <ErrorState
            title="Could not load the analysis bundles"
            detail={error}
            hint="make fetch && make curate && make train && make bundle"
            onRetry={load}
          />
        )}

        {!error && !bundles && (
          <Panel>
            <Loading label="Loading the analysis bundles…" />
          </Panel>
        )}

        {bundles && (
          <>
            {view === "overview" && <Overview bundles={bundles} onNavigate={navigate} />}
            {view === "pipeline" && (
              <div className="space-y-5">
                <Panel
                  title="Pipeline Studio"
                  subtitle="Every stage of the analysis, with the counts the pipeline actually measured. Select a stage to see its parameters and jump to its evidence."
                >
                  <PipelineGraph pipeline={bundles.pipeline} onOpenDetail={navigate} />
                </Panel>

                <Panel
                  title="Follow one record through the workflow"
                  subtitle="The same journey in words, for the stage counts above."
                >
                  <ol className="space-y-3 text-[12.5px] leading-relaxed text-ink-muted">
                    {[
                      `A ChEMBL activity record arrives with an IC50 in nM, an assay ID and a SMILES — one of ${fmtInt(bundles.manifest.dataset_size.activity_records_downloaded)} that matched the server-side filters.`,
                      `Its assay is looked up in the assay snapshot. Unless that assay is confidence 9 (direct single protein), relationship D, assay_type B and bao_format BAO_0000357, the record is dropped — this is where cell-based and homologous-target measurements leave.`,
                      `The record must carry no mutation annotation and an exact '=' relation. ${fmtInt(bundles.manifest.dataset_size.measurements_curated)} measurements survive to this point.`,
                      `Its SMILES is parsed, cleaned, stripped of counter-ions, neutralised and element-checked, keeping stereochemistry. The result is a canonical structure key.`,
                      `All measurements sharing that key are collapsed to their median pIC50 — ${fmtInt(bundles.manifest.dataset_size.distinct_structures)} distinct structures, with ${fmtInt(bundles.manifest.dataset_size.compounds_excluded_discordant)} excluded for disagreeing by more than 1.5 log units.`,
                      `The structure is encoded as a ${String(bundles.manifest.feature_spec.n_bits)}-bit Morgan fingerprint and assigned a Bemis–Murcko scaffold, one of ${fmtInt(bundles.manifest.dataset_size.distinct_scaffolds)}.`,
                      `Its whole scaffold group goes to exactly one split. If that split is 'test', the compound is not seen again until the single final evaluation.`,
                      `Models are selected by scaffold-grouped CV on the training split, then the test split is scored once: MAE ${fmt(bundles.models.results.test.model.mae, 3)} log units on ${fmtInt(bundles.models.results.test.model.n)} compounds.`,
                      `At prediction time, a query molecule's maximum Tanimoto similarity to the training set places it in a novelty band, and the model's measured error for that band is reported alongside the number.`,
                    ].map((step, index) => (
                      <li key={index} className="flex gap-3">
                        <span className="mt-0.5 shrink-0 font-mono text-[11px] text-accent">
                          {String(index + 1).padStart(2, "0")}
                        </span>
                        <span>{step}</span>
                      </li>
                    ))}
                  </ol>
                </Panel>
              </div>
            )}
            {view === "dataset" && <DatasetExplorer bundles={bundles} />}
            {view === "arena" && <ModelArena bundles={bundles} />}
            {view === "predict" && <PredictionLab bundles={bundles} />}
            {view === "evidence" && <Evidence bundles={bundles} />}
          </>
        )}
      </main>

      <Footer bundles={bundles} />
    </div>
  );
}

function Header({
  view,
  onNavigate,
  bundles,
}: {
  view: ViewId;
  onNavigate: (view: string) => void;
  bundles: BundleSet | null;
}) {
  return (
    <header className="sticky top-0 z-20 border-b border-border bg-canvas/92 backdrop-blur-md">
      <div className="mx-auto max-w-[1440px] px-4 sm:px-6">
        <div className="flex flex-wrap items-center justify-between gap-3 py-3">
          <div className="flex items-center gap-3">
            <svg width="26" height="26" viewBox="0 0 32 32" aria-hidden="true">
              {/* A simple ring-and-substituent glyph: a molecule, not a generic logo. */}
              <circle cx="16" cy="11" r="6.5" fill="none" stroke="var(--color-accent)" strokeWidth="1.8" />
              <circle cx="16" cy="11" r="3" fill="none" stroke="var(--color-accent-dim)" strokeWidth="1.2" />
              <line x1="16" y1="17.5" x2="16" y2="24" stroke="var(--color-accent)" strokeWidth="1.8" />
              <circle cx="16" cy="26" r="2.4" fill="var(--color-cyan)" />
              <line x1="22.5" y1="11" x2="28" y2="8" stroke="var(--color-accent)" strokeWidth="1.6" />
              <circle cx="29" cy="7" r="2" fill="var(--color-accent-bright)" />
              <line x1="9.5" y1="11" x2="4" y2="8" stroke="var(--color-accent)" strokeWidth="1.6" />
              <circle cx="3" cy="7" r="2" fill="var(--color-accent-bright)" />
            </svg>
            <div>
              <p className="text-[14px] font-semibold leading-tight tracking-tight text-ink">
                MoleculeLab
              </p>
              <p className="text-[11px] leading-tight text-ink-dim">
                EGFR QSAR workbench
                {bundles && (
                  <>
                    {" · "}
                    <span className="font-mono">
                      {releaseLabel(
                        bundles.manifest.source.database,
                        bundles.manifest.source.release,
                      )}
                    </span>
                  </>
                )}
              </p>
            </div>
          </div>

          {bundles && (
            <div className="hidden items-center gap-4 lg:flex">
              <HeaderMetric
                label="Test MAE"
                value={`${fmt(bundles.manifest.headline.test_mae_log_units, 3)} log₁₀`}
              />
              <HeaderMetric label="Test R²" value={fmt(bundles.manifest.headline.test_r2, 3)} />
              <HeaderMetric
                label="Compounds"
                value={fmtInt(bundles.manifest.dataset_size.compounds_in_dataset)}
              />
              <HeaderMetric
                label="Scaffolds"
                value={fmtInt(bundles.manifest.dataset_size.distinct_scaffolds)}
              />
            </div>
          )}
        </div>

        <nav aria-label="Main views" className="chart-scroll -mb-px">
          <ul className="flex min-w-max gap-1">
            {VIEWS.map((entry) => {
              const active = entry.id === view;
              return (
                <li key={entry.id}>
                  <button
                    type="button"
                    onClick={() => onNavigate(entry.id)}
                    aria-current={active ? "page" : undefined}
                    title={entry.description}
                    className={`border-b-2 px-3 py-2.5 text-[12.5px] font-medium transition-colors ${
                      active
                        ? "border-accent text-accent-bright"
                        : "border-transparent text-ink-dim hover:text-ink-muted"
                    }`}
                  >
                    {entry.label}
                  </button>
                </li>
              );
            })}
          </ul>
        </nav>
      </div>
    </header>
  );
}

function HeaderMetric({ label, value }: { label: string; value: string }) {
  return (
    <div className="text-right">
      <p className="text-[9.5px] font-medium uppercase tracking-wider text-ink-dim">{label}</p>
      <p className="tabular font-mono text-[13px] font-semibold leading-tight text-ink">{value}</p>
    </div>
  );
}

function Footer({ bundles }: { bundles: BundleSet | null }) {
  return (
    <footer className="mt-8 border-t border-border bg-surface/50">
      <div className="mx-auto max-w-[1440px] px-4 py-5 sm:px-6">
        <p className="text-[12px] leading-relaxed text-ink-muted">
          <strong className="text-ink">MoleculeLab</strong> — an independent educational portfolio
          project. Retrospective prediction of biochemical IC50 at wild-type human EGFR from
          molecular fingerprints. Not a clinical, safety, selectivity or molecular-design tool, and
          not affiliated with or endorsed by any institution or company.
        </p>
        {bundles && (
          <p className="mt-2 text-[11px] text-ink-dim">
            Run <Mono>{bundles.manifest.training_run_id}</Mono> · bundles generated{" "}
            {bundles.manifest.generated_utc} · {bundles.manifest.source.license} ·{" "}
            RDKit {bundles.manifest.tool_versions.rdkit}, scikit-learn{" "}
            {bundles.manifest.tool_versions["scikit-learn"]}
          </p>
        )}
      </div>
    </footer>
  );
}
