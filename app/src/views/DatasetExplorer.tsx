/**
 * Dataset Explorer: the real record table, the exclusion funnel, the pIC50
 * distribution, the scaffold table and a molecule gallery rendered from RDKit
 * SVG output.
 *
 * Key presentational rule: records and compounds are different counts and are
 * always labelled as such, because conflating them is how datasets get
 * overstated.
 */

import { useMemo, useState } from "react";
import type { BundleSet, RecordRow } from "../lib/types";
import { fmt, fmtInt, fmtConcentration, releaseLabel, splitColor, truncate } from "../lib/data";
import {
  Badge,
  EmptyState,
  ExternalLink,
  FigureCaption,
  Limitation,
  Molecule,
  Mono,
  Panel,
  Segmented,
  Stat,
} from "../components/ui";
import { FunnelChart, HistogramChart } from "../components/charts";

type SortKey = "pic50" | "mol_weight" | "n_measurements" | "molecule_chembl_id";

export function DatasetExplorer({ bundles }: { bundles: BundleSet }) {
  const { dataset, manifest } = bundles;
  const [query, setQuery] = useState("");
  const [splitFilter, setSplitFilter] = useState<"all" | "train" | "valid" | "test">("all");
  const [sortKey, setSortKey] = useState<SortKey>("pic50");
  const [selected, setSelected] = useState<RecordRow | null>(null);
  const [distributionMode, setDistributionMode] = useState<"all" | "by_split">("all");

  const filtered = useMemo(() => {
    const needle = query.trim().toLowerCase();
    const rows = dataset.record_table.filter((row) => {
      if (splitFilter !== "all" && row.split !== splitFilter) return false;
      if (!needle) return true;
      return (
        row.molecule_chembl_id.toLowerCase().includes(needle) ||
        row.standardized_smiles.toLowerCase().includes(needle) ||
        row.inchikey.toLowerCase().includes(needle)
      );
    });
    return [...rows].sort((a, b) => {
      if (sortKey === "molecule_chembl_id") {
        return a.molecule_chembl_id.localeCompare(b.molecule_chembl_id);
      }
      return (b[sortKey] as number) - (a[sortKey] as number);
    });
  }, [dataset.record_table, query, splitFilter, sortKey]);

  return (
    <div className="space-y-5">
      <Panel
        title="Curated dataset"
        subtitle={`${releaseLabel(manifest.source.database, manifest.source.release)}, retrieved ${manifest.source.retrieved_utc.slice(0, 10)}. One compound = one standardized structure with one aggregated label.`}
      >
        <dl className="grid grid-cols-2 gap-x-5 gap-y-4 sm:grid-cols-4 lg:grid-cols-6">
          <Stat
            label="Activity records"
            value={fmtInt(dataset.counts.activity_records_downloaded)}
            hint="downloaded from the API"
          />
          <Stat
            label="Measurements kept"
            value={fmtInt(dataset.counts.measurements_curated)}
            hint="individual assay results"
          />
          <Stat
            label="Compounds"
            value={fmtInt(dataset.counts.compounds_in_dataset)}
            tone="accent"
            hint="distinct structures"
          />
          <Stat
            label="With replicates"
            value={fmtInt(dataset.counts.compounds_with_replicates)}
            hint={`median spread ${fmt(dataset.replicate_summary.median_range_log_units, 2)} log`}
          />
          <Stat
            label="Discordant"
            value={fmtInt(dataset.counts.compounds_discordant_excluded)}
            tone="warn"
            hint="excluded from primary set"
          />
          <Stat
            label="Scaffolds"
            value={fmtInt(dataset.counts.distinct_scaffolds)}
            hint={`largest group ${fmtInt(dataset.scaffold_size_distribution.largest_group_size)}`}
          />
        </dl>

        <div className="mt-4 rounded-md border border-border bg-surface-2/50 px-4 py-3">
          <p className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">
            Self-check: our pIC50 conversion vs ChEMBL's own value
          </p>
          <p className="mt-1.5 text-[12.5px] leading-relaxed text-ink-muted">
            We compute <Mono>pIC50 = 9 − log10(IC50 nM)</Mono> ourselves rather than trusting
            <Mono> pchembl_value</Mono>, then compare. Across{" "}
            {fmtInt(dataset.pchembl_crosscheck.records_compared)} records the largest absolute
            difference is{" "}
            <strong className="text-ink">{fmt(dataset.pchembl_crosscheck.max_abs_difference, 4)}</strong>{" "}
            log units, inside the {dataset.pchembl_crosscheck.tolerance} rounding tolerance —{" "}
            {dataset.pchembl_crosscheck.within_tolerance ? (
              <Badge tone="good">consistent</Badge>
            ) : (
              <Badge tone="danger">inconsistent</Badge>
            )}
            .
          </p>
        </div>
      </Panel>

      {/* ---------- Funnel ---------- */}
      <div className="grid gap-4 xl:grid-cols-[minmax(0,1.1fr)_minmax(0,1fr)]">
        <Panel
          title="Filter audit funnel"
          subtitle="Every exclusion, in the order applied, with its measured count. A curated dataset is judged by what its author removed."
        >
          <FunnelChart steps={dataset.exclusion_funnel} />
          <FigureCaption label="Figure 3" source="data/curated/exclusion_funnel.json">
            Teal = records retained, red = records dropped at that step, both scaled to the
            starting count. Each step answers exactly one question, so the counts are
            interpretable in isolation.
          </FigureCaption>
        </Panel>

        <Panel
          title="Assay-level rejections"
          subtitle={`${fmtInt(dataset.assay_eligibility.assays_eligible)} of ${fmtInt(dataset.assay_eligibility.assays_total)} assays for this target measure our defined endpoint.`}
        >
          <ul className="space-y-2.5">
            {Object.entries(dataset.assay_eligibility.rejection_counts)
              .sort((a, b) => b[1] - a[1])
              .map(([reason, count]) => {
                const total =
                  dataset.assay_eligibility.assays_total - dataset.assay_eligibility.assays_eligible;
                return (
                  <li key={reason}>
                    <div className="flex items-baseline justify-between gap-3">
                      <p className="text-[12.5px] text-ink">{reason}</p>
                      <p className="tabular shrink-0 font-mono text-[12px] text-danger">
                        −{fmtInt(count)}
                      </p>
                    </div>
                    <div className="mt-1 h-[6px] overflow-hidden rounded-full bg-surface-2">
                      <div
                        className="h-full bg-danger/50"
                        style={{ width: `${(count / total) * 100}%` }}
                        aria-hidden="true"
                      />
                    </div>
                  </li>
                );
              })}
          </ul>

          <Limitation title="Why this step exists at all">
            <p>
              <Mono>bao_format</Mono> and <Mono>confidence_score</Mono> live on the assay record,
              and the API refuses them as activity filters —{" "}
              <Mono>{`{"error_message": "The 'bao_format' field does not allow filtering."}`}</Mono>.
              Eligibility therefore cannot be expressed in one query; it requires downloading the
              assay table and joining locally. A pipeline that skips this keeps every cell-based
              and homologous-target measurement.
            </p>
          </Limitation>
        </Panel>
      </div>

      {/* ---------- Distributions ---------- */}
      <div className="grid gap-4 xl:grid-cols-2">
        <Panel
          title="Potency distribution"
          subtitle="The regression target. Higher pIC50 means lower IC50, i.e. more potent."
          actions={
            <Segmented
              label="Distribution grouping"
              value={distributionMode}
              onChange={setDistributionMode}
              options={[
                { value: "all", label: "All" },
                { value: "by_split", label: "By split" },
              ]}
            />
          }
        >
          <figure className="m-0">
            <div className="chart-scroll">
              {distributionMode === "all" ? (
                <HistogramChart
                  counts={dataset.pic50_distribution.counts}
                  binEdges={dataset.pic50_distribution.bin_edges}
                  xLabel="pIC50 (log₁₀ units) — higher is more potent"
                  width={560}
                  height={250}
                  markers={[
                    { value: dataset.pic50_summary.median, label: "median", color: "var(--color-cyan)" },
                  ]}
                />
              ) : (
                <div className="space-y-4">
                  {(["train", "valid", "test"] as const).map((split) => (
                    <div key={split}>
                      <p className="mb-1 flex items-center gap-2 text-[12px] font-medium text-ink">
                        <span
                          className="inline-block h-2 w-2 rounded-full"
                          style={{ background: splitColor(split) }}
                          aria-hidden="true"
                        />
                        {split} · n={fmtInt(dataset.pic50_by_split[split].n)}
                      </p>
                      <HistogramChart
                        counts={dataset.pic50_by_split[split].counts}
                        binEdges={dataset.pic50_by_split[split].bin_edges}
                        xLabel={split === "test" ? "pIC50 (log₁₀ units)" : ""}
                        yLabel="Compounds"
                        width={540}
                        height={140}
                        color={splitColor(split)}
                      />
                    </div>
                  ))}
                </div>
              )}
            </div>
            <FigureCaption label="Figure 4" source="data/curated/compounds.csv">
              n = {fmtInt(dataset.pic50_summary.n)} compounds. Mean{" "}
              {fmt(dataset.pic50_summary.mean, 2)}, median {fmt(dataset.pic50_summary.median, 2)} (
              {fmtConcentration(Math.pow(10, 9 - dataset.pic50_summary.median))}), SD{" "}
              {fmt(dataset.pic50_summary.sd, 2)}, IQR {fmt(dataset.pic50_summary.p25, 2)}–
              {fmt(dataset.pic50_summary.p75, 2)}. The baseline model's error is essentially this
              distribution's spread, which is what makes it the number to beat.
            </FigureCaption>
          </figure>
        </Panel>

        <Panel
          title="Replicate agreement"
          subtitle={`${fmtInt(dataset.replicate_summary.n_with_replicates)} compounds have more than one measurement. Their spread is the dataset's own noise floor.`}
        >
          {dataset.replicate_range_distribution ? (
            <figure className="m-0">
              <div className="chart-scroll">
                <HistogramChart
                  counts={dataset.replicate_range_distribution.counts}
                  binEdges={dataset.replicate_range_distribution.bin_edges}
                  xLabel="Replicate pIC50 range for one compound (log₁₀ units)"
                  yLabel="Compounds"
                  width={560}
                  height={250}
                  color="var(--color-warn)"
                  markers={[
                    {
                      value: dataset.replicate_summary.discordance_threshold,
                      label: "discordance cutoff",
                    },
                  ]}
                />
              </div>
              <FigureCaption label="Figure 5" source="data/curated/compounds.csv">
                Median spread {fmt(dataset.replicate_summary.median_range_log_units, 2)} log units,
                90th percentile {fmt(dataset.replicate_summary.p90_range_log_units, 2)}. Compounds
                beyond the {dataset.replicate_summary.discordance_threshold} log cutoff were
                excluded as discordant. This matters for interpreting the model: no model can be
                more accurate than the data it learns from, so this spread is an approximate floor
                on achievable error.
              </FigureCaption>
            </figure>
          ) : (
            <EmptyState
              title="No replicated compounds"
              detail="Every compound in this dataset has a single measurement, so replicate agreement cannot be assessed."
            />
          )}
        </Panel>
      </div>

      {/* ---------- Scaffolds ---------- */}
      <Panel
        title="Scaffold concentration"
        subtitle="Bemis–Murcko scaffolds, most populous first. This skew is why a random split would be meaningless."
      >
        <dl className="mb-4 grid grid-cols-2 gap-x-5 gap-y-3 sm:grid-cols-4">
          <Stat label="Singletons" value={fmtInt(dataset.scaffold_size_distribution.singletons)} hint="one compound only" />
          <Stat label="2–9 compounds" value={fmtInt(dataset.scaffold_size_distribution.two_to_nine)} />
          <Stat label="10 or more" value={fmtInt(dataset.scaffold_size_distribution.ten_or_more)} />
          <Stat
            label="Largest group"
            value={fmtInt(dataset.scaffold_size_distribution.largest_group_size)}
            tone="warn"
            hint="compounds sharing one scaffold"
          />
        </dl>

        <div className="chart-scroll">
          <div className="grid min-w-[640px] grid-cols-2 gap-3 sm:grid-cols-3 lg:grid-cols-4">
            {dataset.scaffold_table.slice(0, 12).map((row) => (
              <figure
                key={row.scaffold}
                className="m-0 rounded-md border border-border bg-surface-2/40 p-2.5"
              >
                <Molecule svg={row.svg} alt={`Scaffold ${row.scaffold}`} />
                <figcaption className="mt-2">
                  <p className="tabular font-mono text-[13px] font-semibold text-accent">
                    {fmtInt(row.n_compounds)}
                    <span className="ml-1 text-[10.5px] font-normal text-ink-dim">compounds</span>
                  </p>
                  <p className="mt-1 font-mono text-[9.5px] leading-tight break-all text-ink-dim">
                    {truncate(row.scaffold, 52)}
                  </p>
                  <p className="mt-1 flex gap-1">
                    {row.splits.map((split) => (
                      <span
                        key={split}
                        className="rounded px-1 py-[1px] text-[9px] font-medium"
                        style={{
                          color: splitColor(split),
                          background: "color-mix(in srgb, currentColor 14%, transparent)",
                        }}
                      >
                        {split}
                      </span>
                    ))}
                  </p>
                </figcaption>
              </figure>
            ))}
          </div>
        </div>

        <FigureCaption label="Figure 6" source="data/curated/compounds.csv → scaffold column">
          Each scaffold's split label shows exactly one split, which is the scaffold-grouping
          guarantee made visible: a scaffold never appears in two splits. The top group is the
          4-anilinoquinazoline core shared by the first-generation EGFR inhibitors.
        </FigureCaption>
      </Panel>

      {/* ---------- Gallery ---------- */}
      <Panel
        title="Molecule gallery"
        subtitle="Real compounds from the dataset, spanning the potency range, depicted with RDKit."
      >
        <div className="chart-scroll">
          <div className="grid min-w-[620px] grid-cols-2 gap-3 sm:grid-cols-3 lg:grid-cols-6">
            {dataset.molecule_gallery.map((molecule) => (
              <figure key={molecule.molecule_chembl_id} className="m-0 rounded-md border border-border bg-surface-2/40 p-2.5">
                <Molecule
                  svg={molecule.svg}
                  alt={`2D structure of ${molecule.molecule_chembl_id}, measured pIC50 ${molecule.pic50}`}
                />
                <figcaption className="mt-2">
                  <p className="tabular font-mono text-[13px] font-semibold text-ink">
                    {fmt(molecule.pic50, 2)}
                    <span className="ml-1 text-[10px] font-normal text-ink-dim">pIC50</span>
                  </p>
                  <p className="font-mono text-[10px] text-ink-dim">
                    {fmtConcentration(molecule.ic50_nm)}
                  </p>
                  <p className="mt-1 text-[10px]">
                    <ExternalLink href={molecule.chembl_url}>
                      {molecule.molecule_chembl_id}
                    </ExternalLink>
                  </p>
                  <p className="mt-0.5 text-[9.5px]" style={{ color: splitColor(molecule.split) }}>
                    {molecule.split} · {molecule.n_measurements}{" "}
                    {molecule.n_measurements === 1 ? "measurement" : "measurements"}
                  </p>
                </figcaption>
              </figure>
            ))}
          </div>
        </div>
      </Panel>

      {/* ---------- Record table ---------- */}
      <Panel
        title="Record table"
        subtitle={dataset.record_table_note}
        actions={
          <div className="flex flex-wrap items-center gap-2">
            <Segmented
              label="Filter by split"
              value={splitFilter}
              onChange={setSplitFilter}
              options={[
                { value: "all", label: "All" },
                { value: "train", label: "Train" },
                { value: "valid", label: "Valid" },
                { value: "test", label: "Test" },
              ]}
            />
            <Segmented
              label="Sort by"
              value={sortKey}
              onChange={setSortKey}
              options={[
                { value: "pic50", label: "Potency" },
                { value: "n_measurements", label: "Replicates" },
                { value: "mol_weight", label: "MW" },
                { value: "molecule_chembl_id", label: "ID" },
              ]}
            />
          </div>
        }
      >
        <label className="block">
          <span className="sr-only">Search by ChEMBL molecule ID, SMILES or InChIKey</span>
          <input
            type="search"
            value={query}
            onChange={(event) => setQuery(event.target.value)}
            placeholder="Search ChEMBL ID, SMILES or InChIKey…"
            className="w-full rounded border border-border bg-canvas px-3 py-2 font-mono text-[12.5px] text-ink placeholder:text-ink-dim focus:border-accent-dim focus:outline-none"
          />
        </label>

        <p className="mt-2 text-[11.5px] text-ink-dim" aria-live="polite">
          Showing {fmtInt(filtered.length)} of {fmtInt(dataset.record_table.length)} loaded rows.
          Filtering changes what is displayed; it does not recompute any science.
        </p>

        {filtered.length === 0 ? (
          <div className="mt-3">
            <EmptyState
              title="No compounds match"
              detail="Try a different ChEMBL ID, a SMILES fragment, or clear the split filter."
            />
          </div>
        ) : (
          <div className="chart-scroll mt-3 max-h-[460px] overflow-y-auto rounded border border-border">
            <table className="w-full min-w-[820px] border-collapse text-[12px]">
              <caption className="sr-only">
                Curated compounds with measured pIC50, replicate count, split assignment and
                physicochemical descriptors.
              </caption>
              <thead className="sticky top-0 bg-surface-2">
                <tr className="text-left text-[10.5px] uppercase tracking-wider text-ink-dim">
                  <th scope="col" className="px-3 py-2 font-medium">ChEMBL ID</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">pIC50</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">IC50</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">n</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">range</th>
                  <th scope="col" className="px-3 py-2 font-medium">split</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">MW</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">cLogP</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">TPSA</th>
                  <th scope="col" className="px-3 py-2 text-right font-medium">year</th>
                </tr>
              </thead>
              <tbody>
                {filtered.slice(0, 200).map((row) => (
                  <tr
                    key={row.molecule_chembl_id + row.inchikey}
                    onClick={() => setSelected(row)}
                    className={`cursor-pointer border-t border-border transition-colors hover:bg-surface-2/70 ${
                      selected?.inchikey === row.inchikey ? "bg-surface-2" : ""
                    }`}
                  >
                    <td className="px-3 py-1.5 font-mono text-accent">{row.molecule_chembl_id}</td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink">{fmt(row.pic50, 2)}</td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-muted">
                      {fmtConcentration(row.ic50_nm)}
                    </td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-muted">{row.n_measurements}</td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-dim">
                      {row.n_measurements > 1 ? fmt(row.pic50_range, 2) : "—"}
                    </td>
                    <td className="px-3 py-1.5">
                      <span className="text-[11px] font-medium" style={{ color: splitColor(row.split) }}>
                        {row.split}
                      </span>
                    </td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-dim">{fmt(row.mol_weight, 1)}</td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-dim">{fmt(row.logp_crippen, 2)}</td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-dim">{fmt(row.tpsa, 1)}</td>
                    <td className="tabular px-3 py-1.5 text-right font-mono text-ink-dim">
                      {row.earliest_document_year ?? "—"}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}

        <p className="mt-2 text-[11px] text-ink-dim">
          Units — pIC50: log₁₀, dimensionless. MW: g/mol. cLogP: dimensionless
          (Wildman–Crippen). TPSA: Å². <em>n</em>: source measurements aggregated. range:
          replicate pIC50 spread in log units.
        </p>

        {selected && <RecordDetail row={selected} onClose={() => setSelected(null)} />}
      </Panel>
    </div>
  );
}

function RecordDetail({ row, onClose }: { row: RecordRow; onClose: () => void }) {
  return (
    <div className="mt-4 rounded-md border border-accent-dim bg-surface-2/60 p-4">
      <div className="flex items-start justify-between gap-3">
        <div>
          <p className="text-[10.5px] font-medium uppercase tracking-wider text-ink-dim">
            Selected compound
          </p>
          <h3 className="mt-0.5 font-mono text-[15px] font-semibold text-accent-bright">
            {row.molecule_chembl_id}
          </h3>
        </div>
        <button
          type="button"
          onClick={onClose}
          className="rounded border border-border px-2 py-1 text-[11px] text-ink-dim transition-colors hover:text-ink"
        >
          Close
        </button>
      </div>

      <dl className="mt-3 grid grid-cols-2 gap-x-5 gap-y-3 sm:grid-cols-4">
        <Stat label="Measured pIC50" value={fmt(row.pic50, 3)} tone="accent" />
        <Stat label="IC50" value={fmtConcentration(row.ic50_nm)} />
        <Stat label="Source measurements" value={fmtInt(row.n_measurements)} />
        <Stat label="Split" value={row.split} />
        <Stat label="Distinct assays" value={fmtInt(row.assay_count)} />
        <Stat label="Distinct documents" value={fmtInt(row.document_count)} />
        <Stat label="Earliest publication" value={row.earliest_document_year ? String(row.earliest_document_year) : "—"} />
        <Stat
          label="Replicate spread"
          value={row.n_measurements > 1 ? `${fmt(row.pic50_range, 3)} log` : "—"}
        />
      </dl>

      <div className="mt-3 space-y-2 border-t border-border pt-3">
        <div>
          <p className="text-[10.5px] font-medium uppercase tracking-wider text-ink-dim">
            Standardized SMILES
          </p>
          <Mono className="mt-0.5 block">{row.standardized_smiles}</Mono>
        </div>
        <div>
          <p className="text-[10.5px] font-medium uppercase tracking-wider text-ink-dim">InChIKey</p>
          <Mono className="mt-0.5 block">{row.inchikey}</Mono>
        </div>
        <div>
          <p className="text-[10.5px] font-medium uppercase tracking-wider text-ink-dim">
            Bemis–Murcko scaffold
          </p>
          <Mono className="mt-0.5 block">{row.scaffold}</Mono>
        </div>
      </div>

      <p className="mt-3 border-t border-border pt-3 text-[12px]">
        <ExternalLink href={row.chembl_url}>
          Open {row.molecule_chembl_id} in ChEMBL
        </ExternalLink>
        <span className="ml-2 text-ink-dim">— the exact source record for this label.</span>
      </p>
    </div>
  );
}
