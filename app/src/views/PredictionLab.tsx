/**
 * Prediction Lab: live inference through the FastAPI service.
 *
 * Rules this view enforces:
 *   * If the service is unreachable, say so plainly and restrict to
 *     precomputed examples. Never pretend arbitrary input works.
 *   * Show the standardized structure, not just the input, so the user can see
 *     what was actually predicted on.
 *   * Never show a bare number: every prediction carries its novelty band, the
 *     model's measured historical error in that band, and the nearest real
 *     training compounds with their real measured values.
 *   * If the query is a training compound, label it as memorisation.
 */

import { useEffect, useRef, useState } from "react";
import type { BundleSet, ExampleMolecule, HealthResponse, PredictResponse } from "../lib/types";
import {
  API_BASE,
  PredictionError,
  checkHealth,
  fmt,
  fmtConcentration,
  fmtInt,
  fmtPct,
  noveltyColor,
  predict,
  splitColor,
} from "../lib/data";
import {
  Badge,
  EmptyState,
  ErrorState,
  ExternalLink,
  Limitation,
  Loading,
  Molecule,
  Mono,
  Panel,
  Stat,
} from "../components/ui";
import { BitVector } from "../components/charts";

type Status = "idle" | "checking" | "ready" | "offline";

export function PredictionLab({ bundles }: { bundles: BundleSet }) {
  const { examples, manifest, models } = bundles;
  const [status, setStatus] = useState<Status>("checking");
  const [health, setHealth] = useState<HealthResponse | null>(null);
  const [smiles, setSmiles] = useState("");
  const [result, setResult] = useState<PredictResponse | null>(null);
  const [error, setError] = useState<PredictionError | null>(null);
  const [busy, setBusy] = useState(false);
  const abortRef = useRef<AbortController | null>(null);

  useEffect(() => {
    const controller = new AbortController();
    setStatus("checking");
    checkHealth(controller.signal).then((response) => {
      if (controller.signal.aborted) return;
      setHealth(response);
      setStatus(response && response.status === "ok" ? "ready" : "offline");
    });
    return () => controller.abort();
  }, []);

  const runPrediction = async (value: string) => {
    const trimmed = value.trim();
    if (!trimmed) return;
    abortRef.current?.abort();
    const controller = new AbortController();
    abortRef.current = controller;

    setBusy(true);
    setError(null);
    try {
      const response = await predict(trimmed, controller.signal);
      if (!controller.signal.aborted) setResult(response);
    } catch (caught) {
      if (controller.signal.aborted) return;
      if (caught instanceof PredictionError) {
        setError(caught);
        setResult(null);
      } else {
        setError(
          new PredictionError({
            error: "network",
            detail:
              "Could not reach the prediction service. Start it with `make api` and reload.",
            kind: "service",
          }),
        );
        setResult(null);
      }
    } finally {
      if (!controller.signal.aborted) setBusy(false);
    }
  };

  const retryHealth = () => {
    setStatus("checking");
    checkHealth().then((response) => {
      setHealth(response);
      setStatus(response && response.status === "ok" ? "ready" : "offline");
    });
  };

  const runIdMismatch =
    health?.run_id && health.run_id !== manifest.training_run_id ? health.run_id : null;

  return (
    <div className="space-y-5">
      {/* ---------- Service state ---------- */}
      <Panel
        title="Prediction service"
        subtitle="Live inference runs against the saved model artifact through a local FastAPI service."
        actions={
          status === "ready" ? (
            <Badge tone="good">online</Badge>
          ) : status === "checking" ? (
            <Badge tone="muted">checking…</Badge>
          ) : (
            <Badge tone="warn">offline — examples only</Badge>
          )
        }
      >
        {status === "checking" && <Loading label="Contacting the prediction service…" />}

        {status === "offline" && (
          <div className="space-y-3">
            <ErrorState
              title="Prediction service unavailable"
              detail={
                health?.detail ??
                `No service is answering at ${API_BASE}. The dashboard, dataset and all held-out results on the other pages are complete and need no backend — only live prediction for arbitrary molecules requires it.`
              }
              hint="uv run uvicorn api.main:app --port 8000   (or: make api)"
              onRetry={retryHealth}
            />
            <Limitation title="What you can still do">
              <p>
                The precomputed examples below are real compounds from the curated dataset with
                their real measured values. They are shown for reference, but no prediction can be
                computed while the service is down — this page will not fabricate one.
              </p>
            </Limitation>
          </div>
        )}

        {status === "ready" && health && (
          <>
            <dl className="grid grid-cols-2 gap-x-5 gap-y-4 sm:grid-cols-4">
              <Stat label="Serving run" value={<span className="text-[12px]">{health.run_id}</span>} />
              <Stat label="Model" value={health.model_name?.replace(/_/g, " ") ?? "—"} />
              <Stat
                label="Training reference"
                value={fmtInt(health.n_training_reference)}
                hint="compounds for similarity search"
              />
              <Stat
                label="Interval"
                value={`±${fmt(health.conformal?.half_width_log_units, 3)}`}
                unit="log₁₀"
                hint={`${fmtPct(health.conformal?.nominal_coverage, 0)} nominal`}
              />
            </dl>
            {runIdMismatch && (
              <div className="mt-3">
                <Limitation title="Run mismatch">
                  <p>
                    The service is serving run <Mono>{runIdMismatch}</Mono> but this page's charts
                    were built from <Mono>{manifest.training_run_id}</Mono>. Predictions here may
                    not correspond to the metrics shown on the other pages. Re-run{" "}
                    <Mono>make bundle</Mono> to realign them.
                  </p>
                </Limitation>
              </div>
            )}
          </>
        )}
      </Panel>

      {/* ---------- Input ---------- */}
      <Panel
        title="Predict a molecule"
        subtitle={`Enter a SMILES string (up to ${examples.bounds.max_smiles_length} characters, ${examples.bounds.max_heavy_atoms} heavy atoms). Input is parsed and standardized server-side.`}
      >
        <form
          onSubmit={(event) => {
            event.preventDefault();
            void runPrediction(smiles);
          }}
          className="space-y-3"
        >
          <label className="block">
            <span className="text-[12px] font-medium text-ink-muted">SMILES</span>
            <textarea
              value={smiles}
              onChange={(event) => setSmiles(event.target.value)}
              rows={2}
              maxLength={examples.bounds.max_smiles_length}
              disabled={status !== "ready"}
              placeholder={
                status === "ready"
                  ? "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"
                  : "The prediction service is offline"
              }
              className="mt-1 w-full resize-y rounded border border-border bg-canvas px-3 py-2 font-mono text-[12.5px] text-ink placeholder:text-ink-dim focus:border-accent-dim focus:outline-none disabled:cursor-not-allowed disabled:opacity-50"
            />
          </label>

          <div className="flex flex-wrap items-center gap-2">
            <button
              type="submit"
              disabled={status !== "ready" || busy || !smiles.trim()}
              className="rounded border border-accent-dim bg-accent/15 px-4 py-2 text-[13px] font-medium text-accent-bright transition-colors hover:bg-accent/25 disabled:cursor-not-allowed disabled:opacity-40"
            >
              {busy ? "Predicting…" : "Predict pIC50"}
            </button>
            <button
              type="button"
              onClick={() => {
                setSmiles("");
                setResult(null);
                setError(null);
              }}
              className="rounded border border-border-bright px-3 py-2 text-[12.5px] text-ink-muted transition-colors hover:text-ink"
            >
              Clear
            </button>
            <p className="tabular font-mono text-[11px] text-ink-dim">
              {smiles.length}/{examples.bounds.max_smiles_length} characters
            </p>
          </div>

          <p className="text-[11.5px] leading-relaxed text-ink-dim">
            Permitted elements: <Mono>{examples.bounds.allowed_elements.join(" ")}</Mono>. Anything
            else is refused rather than extrapolated on. No URLs, files or code are accepted.
          </p>
        </form>

        {error && (
          <div className="mt-4">
            <ErrorState
              title={
                error.payload.kind === "input"
                  ? "That input cannot be used"
                  : "The service could not answer"
              }
              detail={error.payload.detail}
              hint={
                error.payload.allowed_elements
                  ? `Permitted elements: ${error.payload.allowed_elements.join(", ")}`
                  : undefined
              }
              onRetry={() => void runPrediction(smiles)}
            />
          </div>
        )}
      </Panel>

      {/* ---------- Result ---------- */}
      {busy && !result && (
        <Panel>
          <Loading label="Standardizing structure, featurising and searching for analogues…" />
        </Panel>
      )}

      {result && <PredictionResult result={result} bundles={bundles} />}

      {!result && !busy && !error && (
        <Panel>
          <EmptyState
            title="No prediction yet"
            detail={
              status === "ready"
                ? "Enter a SMILES string above, or pick one of the verified examples below to see how a molecule travels through standardization, featurisation and inference."
                : "Start the prediction service to compute a prediction for an arbitrary molecule."
            }
          />
        </Panel>
      )}

      {/* ---------- Examples ---------- */}
      <Panel
        title="Verified examples"
        subtitle={examples.note}
      >
        <div className="chart-scroll">
          <div className="grid min-w-[640px] grid-cols-2 gap-3 sm:grid-cols-3">
            {examples.examples.map((example) => (
              <ExampleCard
                key={`${example.molecule_chembl_id}-${example.split}-${example.measured_pic50}`}
                example={example}
                disabled={status !== "ready"}
                onUse={() => {
                  setSmiles(example.smiles);
                  void runPrediction(example.smiles);
                }}
              />
            ))}
          </div>
        </div>

        <Limitation title="Why the split label matters on these cards">
          <p>
            A training compound's prediction is close to a lookup of memorised chemistry and is not
            evidence that the model works. Only the held-out test compounds are a genuine test, and
            even then they were used once, after selection. Predicting a training molecule is
            useful for seeing the mechanics, not for judging accuracy.
          </p>
        </Limitation>
      </Panel>

      {/* ---------- Standing caveat ---------- */}
      <Panel title="How to read any prediction from this model">
        <ul className="space-y-2 text-[12.5px] leading-relaxed text-ink-muted">
          {[
            `A predicted pIC50 estimates one quantity: half-maximal inhibition of purified wild-type ${manifest.target.pref_name} in a biochemical assay, reported in log₁₀ units.`,
            `The typical error on genuinely unseen scaffolds is ${fmt(models.results.test.model.mae, 2)} log units, which is roughly a ${fmt(Math.pow(10, models.results.test.model.mae), 0)}× factor in IC50. For novel chemistry it is worse — check the novelty band on every result.`,
            "The interval shown is a conformal interval whose coverage guarantee assumes the query is exchangeable with the validation set. Scaffold-novel molecules break that assumption, and the measured coverage per band is reported rather than hidden.",
            "Nothing here speaks to cellular activity, selectivity against other kinases, permeability, metabolic stability, toxicity or efficacy.",
          ].map((item) => (
            <li key={item} className="flex gap-2">
              <span className="mt-[7px] h-1 w-1 shrink-0 rounded-full bg-ink-dim" aria-hidden="true" />
              <span>{item}</span>
            </li>
          ))}
        </ul>
      </Panel>
    </div>
  );
}

function ExampleCard({
  example,
  onUse,
  disabled,
}: {
  example: ExampleMolecule;
  onUse: () => void;
  disabled: boolean;
}) {
  return (
    <figure className="m-0 flex flex-col rounded-md border border-border bg-surface-2/40 p-3">
      <Molecule
        svg={example.svg}
        alt={`2D structure of ${example.molecule_chembl_id}, measured pIC50 ${example.measured_pic50}`}
      />
      <figcaption className="mt-2 flex-1">
        <p className="text-[11px] font-medium" style={{ color: splitColor(example.split) }}>
          {example.split_label}
        </p>
        <p className="tabular mt-1 font-mono text-[14px] font-semibold text-ink">
          {fmt(example.measured_pic50, 2)}
          <span className="ml-1 text-[10px] font-normal text-ink-dim">measured pIC50</span>
        </p>
        <p className="font-mono text-[10.5px] text-ink-dim">
          {fmtConcentration(example.measured_ic50_nm)} ·{" "}
          {example.n_measurements}{" "}
          {example.n_measurements === 1 ? "measurement" : "measurements"}
        </p>
        <p className="mt-1 text-[10.5px]">
          <ExternalLink href={example.chembl_url}>{example.molecule_chembl_id}</ExternalLink>
        </p>
      </figcaption>
      <button
        type="button"
        onClick={onUse}
        disabled={disabled}
        className="mt-2.5 w-full rounded border border-border-bright bg-surface px-2 py-1.5 text-[11.5px] font-medium text-ink-muted transition-colors hover:border-accent-dim hover:text-accent-bright disabled:cursor-not-allowed disabled:opacity-40"
      >
        {disabled ? "Service offline" : "Predict this →"}
      </button>
    </figure>
  );
}

function PredictionResult({
  result,
  bundles,
}: {
  result: PredictResponse;
  bundles: BundleSet;
}) {
  const domain = result.applicability_domain;
  const band = noveltyColor(domain.novelty_bin);
  const { models } = bundles;
  const measuredCoverage = result.prediction.interval_measured_coverage_in_this_band;

  return (
    <div className="space-y-4">
      <Panel
        title="Prediction"
        subtitle={`Computed live from the saved model artifact of run ${result.run_id}${result.cached ? " (served from cache)" : ""}.`}
        actions={
          <div className="flex flex-wrap items-center gap-2">
            {result.is_exact_training_compound && <Badge tone="warn">training compound</Badge>}
            {!domain.in_domain && <Badge tone="danger">out of domain</Badge>}
            <Badge mono>{fmt(result.elapsed_ms, 0)} ms</Badge>
          </div>
        }
      >
        <div className="grid gap-5 lg:grid-cols-[minmax(0,260px)_minmax(0,1fr)]">
          <div>
            <Molecule
              svg={result.svg}
              alt={`2D structure of the submitted molecule, standardized SMILES ${result.standardized_smiles}`}
            />
            <dl className="mt-3 space-y-2 text-[11.5px]">
              <div>
                <dt className="font-medium uppercase tracking-wider text-ink-dim">
                  Standardized SMILES
                </dt>
                <dd>
                  <Mono className="block">{result.standardized_smiles}</Mono>
                </dd>
              </div>
              <div>
                <dt className="font-medium uppercase tracking-wider text-ink-dim">InChIKey</dt>
                <dd>
                  <Mono className="block">{result.inchikey}</Mono>
                </dd>
              </div>
            </dl>
            <div className="mt-2 flex flex-wrap gap-1.5">
              {result.standardization.salt_or_counterion_removed && (
                <Badge tone="muted">counter-ion removed</Badge>
              )}
              {result.standardization.charge_neutralised && (
                <Badge tone="muted">charge neutralised</Badge>
              )}
              {result.standardization.has_stereocentres && (
                <Badge tone="muted">stereocentres retained</Badge>
              )}
            </div>
            {result.standardized_smiles !== result.input_smiles && (
              <p className="mt-2 text-[11px] leading-relaxed text-ink-dim">
                Your input was standardized before prediction. The structure above is what the
                model actually saw.
              </p>
            )}
          </div>

          <div>
            <div
              className="rounded-lg border px-5 py-4"
              style={{ borderColor: band, background: "color-mix(in srgb, var(--color-surface-2) 80%, transparent)" }}
            >
              <p className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">
                Predicted pIC50
              </p>
              <p className="tabular mt-1 font-mono text-[42px] font-semibold leading-none text-ink">
                {fmt(result.prediction.pic50, 2)}
              </p>
              <p className="mt-1.5 text-[13px] text-ink-muted">
                indicative IC50 ≈{" "}
                <span className="font-mono text-ink">
                  {fmtConcentration(result.prediction.indicative_ic50_nm)}
                </span>
              </p>
              <p className="tabular mt-2 font-mono text-[12.5px] text-ink-muted">
                {fmtPct(result.prediction.interval_nominal_coverage, 0)} interval:{" "}
                {fmt(result.prediction.interval_low_pic50, 2)} –{" "}
                {fmt(result.prediction.interval_high_pic50, 2)} pIC50
              </p>
              <p className="mt-1 text-[11.5px] text-ink-dim">
                {result.prediction.units}. The interval is ±
                {fmt(models.conformal.half_width, 2)} log units wide, i.e. roughly a{" "}
                {fmt(Math.pow(10, 2 * models.conformal.half_width), 0)}× window in concentration.
              </p>
            </div>

            <dl className="mt-4 grid grid-cols-2 gap-x-5 gap-y-4 sm:grid-cols-3">
              <Stat
                label="Nearest training analogue"
                value={fmt(domain.max_tanimoto, 3)}
                unit="Tanimoto"
                tone={domain.in_domain ? "accent" : "warn"}
              />
              <Stat
                label="Novelty band"
                value={<span style={{ color: band }}>{domain.novelty_bin}</span>}
              />
              <Stat
                label="Model's past error here"
                value={
                  domain.historical_mae_in_bin !== null
                    ? fmt(domain.historical_mae_in_bin, 2)
                    : "—"
                }
                unit="log₁₀"
                hint={
                  domain.bin_sample_size
                    ? `measured on n=${domain.bin_sample_size} held-out compounds`
                    : "no held-out data in this band"
                }
              />
              {measuredCoverage !== null && (
                <Stat
                  label="Measured interval coverage"
                  value={fmtPct(measuredCoverage, 1)}
                  tone={
                    measuredCoverage < result.prediction.interval_nominal_coverage - 0.05
                      ? "warn"
                      : "default"
                  }
                  hint={`in the '${domain.novelty_bin}' band`}
                />
              )}
            </dl>
          </div>
        </div>

        {domain.warnings.length > 0 && (
          <div className="mt-4 space-y-2">
            {domain.warnings.map((warning) => (
              <Limitation key={warning} title={warning.startsWith("OUT OF DOMAIN") ? "Out of domain" : "Context"}>
                <p>{warning}</p>
              </Limitation>
            ))}
          </div>
        )}

        {result.prediction.training_hit_note && (
          <div className="mt-3 rounded-md border border-warn-dim bg-warn/[0.06] px-4 py-3">
            <p className="text-[12.5px] leading-relaxed text-ink-muted">
              <strong className="text-warn">Training-set hit.</strong>{" "}
              {result.prediction.training_hit_note}
            </p>
          </div>
        )}

        <p className="mt-4 border-t border-border pt-3 text-[12px] leading-relaxed text-warn">
          {result.disclaimer}
        </p>
      </Panel>

      {/* ---------- Nearest analogues ---------- */}
      <Panel
        title="Nearest training analogues"
        subtitle="Real compounds from the training set with their real measured values. This is the evidence behind the prediction."
      >
        {domain.nearest_analogs.length === 0 ? (
          <EmptyState
            title="No analogues found"
            detail="The training reference set returned no neighbours, which should not happen for a valid structure. Treat this prediction as unusable."
          />
        ) : (
          <div className="chart-scroll">
            <table className="w-full min-w-[640px] border-collapse text-[12px]">
              <caption className="sr-only">
                The five most similar training compounds, with Tanimoto similarity and measured
                potency.
              </caption>
              <thead>
                <tr className="border-b border-border text-left text-[10.5px] uppercase tracking-wider text-ink-dim">
                  <th scope="col" className="py-2 pr-3 font-medium">ChEMBL ID</th>
                  <th scope="col" className="py-2 pr-3 text-right font-medium">Tanimoto</th>
                  <th scope="col" className="py-2 pr-3 text-right font-medium">Measured pIC50</th>
                  <th scope="col" className="py-2 pr-3 text-right font-medium">IC50</th>
                  <th scope="col" className="py-2 pr-3 text-right font-medium">Δ vs predicted</th>
                  <th scope="col" className="py-2 pr-3 text-right font-medium">n</th>
                  <th scope="col" className="py-2 font-medium">SMILES</th>
                </tr>
              </thead>
              <tbody>
                {domain.nearest_analogs.map((analog) => {
                  const delta = analog.measured_pic50 - result.prediction.pic50;
                  return (
                    <tr key={analog.molecule_chembl_id + analog.tanimoto} className="border-b border-border/60">
                      <td className="py-1.5 pr-3">
                        <ExternalLink href={analog.chembl_url}>
                          {analog.molecule_chembl_id}
                        </ExternalLink>
                      </td>
                      <td
                        className="tabular py-1.5 pr-3 text-right font-mono"
                        style={{ color: noveltyColor(bandFor(analog.tanimoto)) }}
                      >
                        {fmt(analog.tanimoto, 3)}
                      </td>
                      <td className="tabular py-1.5 pr-3 text-right font-mono text-ink">
                        {fmt(analog.measured_pic50, 2)}
                      </td>
                      <td className="tabular py-1.5 pr-3 text-right font-mono text-ink-muted">
                        {fmtConcentration(analog.measured_ic50_nm)}
                      </td>
                      <td className="tabular py-1.5 pr-3 text-right font-mono text-ink-dim">
                        {delta > 0 ? "+" : ""}
                        {fmt(delta, 2)}
                      </td>
                      <td className="tabular py-1.5 pr-3 text-right font-mono text-ink-dim">
                        {analog.n_measurements}
                      </td>
                      <td className="py-1.5 font-mono text-[10px] break-all text-ink-dim">
                        {analog.standardized_smiles.length > 46
                          ? `${analog.standardized_smiles.slice(0, 45)}…`
                          : analog.standardized_smiles}
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        )}
        <p className="mt-3 text-[12px] leading-relaxed text-ink-dim">
          If these analogues span a wide potency range, the local structure–activity relationship
          is steep and the prediction is correspondingly fragile — a small structural change in
          this region produces a large change in measured potency. Comparing the prediction against
          these measured values is the most direct sanity check available.
        </p>
      </Panel>

      {/* ---------- Features ---------- */}
      <div className="grid gap-4 xl:grid-cols-2">
        <Panel
          title="How this molecule was encoded"
          subtitle="The fingerprint the model actually received."
        >
          <BitVector
            onBits={result.fingerprint.on_bits}
            nBits={result.fingerprint.n_bits_total}
          />
          <p className="mt-3 text-[12px] leading-relaxed text-ink-muted">
            {result.fingerprint.note}
          </p>

          {result.fingerprint.example_environments.length > 0 && (
            <details className="mt-3 border-t border-border pt-3">
              <summary className="cursor-pointer text-[11.5px] font-medium text-ink-muted hover:text-ink">
                What set the first few bits ({result.fingerprint.example_environments.length} shown)
              </summary>
              <div className="chart-scroll mt-2">
                <table className="w-full min-w-[380px] border-collapse text-[11.5px]">
                  <thead>
                    <tr className="border-b border-border text-left text-[10px] uppercase tracking-wider text-ink-dim">
                      <th scope="col" className="py-1 pr-3 font-medium">Bit</th>
                      <th scope="col" className="py-1 pr-3 font-medium">Centre atom</th>
                      <th scope="col" className="py-1 pr-3 text-right font-medium">Radius</th>
                      <th scope="col" className="py-1 text-right font-medium">Occurrences</th>
                    </tr>
                  </thead>
                  <tbody>
                    {result.fingerprint.example_environments.map((env) => (
                      <tr key={env.bit} className="border-b border-border/50">
                        <td className="py-1 pr-3 font-mono text-ink-muted">{env.bit}</td>
                        <td className="py-1 pr-3 font-mono text-ink-muted">
                          {env.centre_atom_symbol}
                          {env.centre_is_aromatic ? " (aromatic)" : ""} @{env.centre_atom_index}
                        </td>
                        <td className="tabular py-1 pr-3 text-right font-mono text-ink-dim">{env.radius}</td>
                        <td className="tabular py-1 text-right font-mono text-ink-dim">{env.n_occurrences}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
              <p className="mt-2 text-[11px] leading-relaxed text-ink-dim">
                This shows which atom environment set a bit, not why the molecule is predicted
                potent. Several unrelated environments can collide onto one folded bit, so a bit is
                not a chemical group and carries no mechanism.
              </p>
            </details>
          )}
        </Panel>

        <Panel
          title="Physicochemical descriptors"
          subtitle="Computed with RDKit for context. These are not model inputs."
        >
          <dl className="grid grid-cols-2 gap-x-5 gap-y-3 sm:grid-cols-3">
            {Object.entries(result.descriptors).map(([key, value]) => (
              <Stat
                key={key}
                label={key.replace(/_/g, " ")}
                value={fmt(value, Number.isInteger(value) ? 0 : 2)}
                hint={result.descriptor_units[key]}
              />
            ))}
          </dl>
          <p className="mt-3 border-t border-border pt-3 text-[12px] leading-relaxed text-ink-dim">
            The model was trained on the fingerprint alone, so these descriptors do not influence
            the prediction. They are shown because they let a chemist judge quickly whether the
            molecule is drug-like at all, which the fingerprint does not reveal.
          </p>
        </Panel>
      </div>
    </div>
  );
}

/** Map a similarity to the band label used for colouring analogue rows. */
function bandFor(similarity: number): string {
  if (similarity >= 0.85) return "near-duplicate";
  if (similarity >= 0.7) return "close analogue";
  if (similarity >= 0.55) return "related";
  if (similarity >= 0.4) return "novel";
  return "very novel";
}
