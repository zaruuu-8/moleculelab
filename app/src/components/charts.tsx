/**
 * Charts, hand-built as inline SVG.
 *
 * Deliberately not a charting library: these plots need exact control over
 * axis labels with units, identity lines, threshold markers, sample-size
 * annotations and a colour encoding that carries data semantics. Every chart
 * here states its units and its n, because a scientific chart without them is
 * decoration.
 *
 * Each also renders an accessible text summary and offers a table alternative
 * through the surrounding view.
 */

import { useId, useMemo, useState } from "react";
import { fmt, fmtInt, noveltyColor } from "../lib/data";

const AXIS = "var(--color-border-bright)";
const TICK_TEXT = "var(--color-ink-dim)";
const LABEL_TEXT = "var(--color-ink-muted)";

function niceTicks(min: number, max: number, count = 5): number[] {
  if (!Number.isFinite(min) || !Number.isFinite(max) || min === max) return [min];
  const span = max - min;
  const rawStep = span / count;
  const magnitude = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const normalized = rawStep / magnitude;
  const step =
    (normalized >= 5 ? 5 : normalized >= 2 ? 2 : normalized >= 1 ? 1 : 0.5) * magnitude;
  const start = Math.ceil(min / step) * step;
  const ticks: number[] = [];
  for (let v = start; v <= max + step * 1e-9; v += step) {
    ticks.push(Math.round(v * 1e6) / 1e6);
  }
  return ticks;
}

/* ====================================================================== */
/* Scatter: predicted vs measured, with identity line                      */
/* ====================================================================== */

export interface ScatterPoint {
  x: number;
  y: number;
  color?: string;
  label?: string;
  group?: string;
}

export function ScatterPlot({
  points,
  xLabel,
  yLabel,
  width = 560,
  height = 440,
  identityLine = true,
  errorBand,
  colorLegend,
}: {
  points: ScatterPoint[];
  xLabel: string;
  yLabel: string;
  width?: number;
  height?: number;
  identityLine?: boolean;
  /** Half-width in data units for a shaded +/- band around the identity line. */
  errorBand?: number;
  colorLegend?: { label: string; color: string }[];
}) {
  const titleId = useId();
  const [hover, setHover] = useState<ScatterPoint | null>(null);

  const margin = { top: 14, right: 16, bottom: 56, left: 62 };
  const plotW = width - margin.left - margin.right;
  const plotH = height - margin.top - margin.bottom;

  const bounds = useMemo(() => {
    if (!points.length) return { lo: 0, hi: 1 };
    const all = points.flatMap((p) => [p.x, p.y]);
    const lo = Math.floor(Math.min(...all) * 2) / 2 - 0.25;
    const hi = Math.ceil(Math.max(...all) * 2) / 2 + 0.25;
    return { lo, hi };
  }, [points]);

  // Shared scale on both axes: a predicted-vs-measured plot is only readable
  // if the identity line is at 45 degrees.
  const sx = (v: number) => ((v - bounds.lo) / (bounds.hi - bounds.lo)) * plotW;
  const sy = (v: number) => plotH - ((v - bounds.lo) / (bounds.hi - bounds.lo)) * plotH;
  const ticks = niceTicks(bounds.lo, bounds.hi, 6);

  if (!points.length) {
    return <p className="py-10 text-center text-[13px] text-ink-dim">No points to plot.</p>;
  }

  return (
    <div>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        width="100%"
        style={{ maxWidth: width, height: "auto" }}
        role="img"
        aria-labelledby={titleId}
      >
        <title id={titleId}>
          {`Scatter plot of ${yLabel} against ${xLabel} for ${points.length} compounds, with a dashed identity line showing perfect prediction.`}
        </title>
        <g transform={`translate(${margin.left},${margin.top})`}>
          {ticks.map((t) => (
            <g key={`grid-${t}`}>
              <line x1={sx(t)} y1={0} x2={sx(t)} y2={plotH} stroke={AXIS} strokeOpacity={0.3} />
              <line x1={0} y1={sy(t)} x2={plotW} y2={sy(t)} stroke={AXIS} strokeOpacity={0.3} />
            </g>
          ))}

          {errorBand !== undefined && (
            <polygon
              points={[
                `${sx(bounds.lo)},${sy(bounds.lo + errorBand)}`,
                `${sx(bounds.hi)},${sy(bounds.hi + errorBand)}`,
                `${sx(bounds.hi)},${sy(bounds.hi - errorBand)}`,
                `${sx(bounds.lo)},${sy(bounds.lo - errorBand)}`,
              ].join(" ")}
              fill="var(--color-accent)"
              fillOpacity={0.07}
            />
          )}

          {identityLine && (
            <line
              x1={sx(bounds.lo)}
              y1={sy(bounds.lo)}
              x2={sx(bounds.hi)}
              y2={sy(bounds.hi)}
              stroke="var(--color-ink-muted)"
              strokeWidth={1.25}
              strokeDasharray="5 4"
            />
          )}

          {points.map((p, i) => (
            <circle
              key={i}
              cx={sx(p.x)}
              cy={sy(p.y)}
              r={hover === p ? 5 : 2.9}
              fill={p.color ?? "var(--color-accent)"}
              fillOpacity={hover === p ? 1 : 0.62}
              stroke={hover === p ? "var(--color-ink)" : "none"}
              strokeWidth={1}
              onMouseEnter={() => setHover(p)}
              onMouseLeave={() => setHover(null)}
            />
          ))}

          {/* Axes */}
          <line x1={0} y1={plotH} x2={plotW} y2={plotH} stroke={AXIS} strokeWidth={1.25} />
          <line x1={0} y1={0} x2={0} y2={plotH} stroke={AXIS} strokeWidth={1.25} />

          {ticks.map((t) => (
            <g key={`tick-${t}`}>
              <text
                x={sx(t)}
                y={plotH + 16}
                textAnchor="middle"
                fontSize={10.5}
                fill={TICK_TEXT}
                fontFamily="var(--font-mono)"
              >
                {t}
              </text>
              <text
                x={-9}
                y={sy(t) + 3.5}
                textAnchor="end"
                fontSize={10.5}
                fill={TICK_TEXT}
                fontFamily="var(--font-mono)"
              >
                {t}
              </text>
            </g>
          ))}

          <text x={plotW / 2} y={plotH + 40} textAnchor="middle" fontSize={11.5} fill={LABEL_TEXT}>
            {xLabel}
          </text>
          <text
            transform={`translate(${-46},${plotH / 2}) rotate(-90)`}
            textAnchor="middle"
            fontSize={11.5}
            fill={LABEL_TEXT}
          >
            {yLabel}
          </text>

          <text x={plotW - 4} y={12} textAnchor="end" fontSize={10.5} fill={TICK_TEXT}>
            n = {fmtInt(points.length)}
          </text>
        </g>
      </svg>

      <div className="mt-2 flex min-h-[34px] flex-wrap items-center justify-between gap-3">
        {colorLegend && (
          <ul className="flex flex-wrap items-center gap-x-3 gap-y-1">
            {colorLegend.map((entry) => (
              <li key={entry.label} className="flex items-center gap-1.5 text-[11.5px] text-ink-muted">
                <span
                  className="inline-block h-2 w-2 rounded-full"
                  style={{ background: entry.color }}
                  aria-hidden="true"
                />
                {entry.label}
              </li>
            ))}
          </ul>
        )}
        <p className="tabular font-mono text-[11.5px] text-ink-dim" aria-live="polite">
          {hover
            ? `${hover.label ?? ""} measured ${fmt(hover.x, 2)} → predicted ${fmt(hover.y, 2)} (error ${fmt(hover.y - hover.x, 2)})`
            : "Hover a point for its values. Dashed line = perfect prediction."}
        </p>
      </div>
    </div>
  );
}

/* ====================================================================== */
/* Histogram                                                               */
/* ====================================================================== */

export function HistogramChart({
  counts,
  binEdges,
  xLabel,
  yLabel = "Compounds",
  width = 560,
  height = 240,
  color = "var(--color-accent)",
  markers,
}: {
  counts: number[];
  binEdges: number[];
  xLabel: string;
  yLabel?: string;
  width?: number;
  height?: number;
  color?: string;
  markers?: { value: number; label: string; color?: string }[];
}) {
  const titleId = useId();
  const [hover, setHover] = useState<number | null>(null);

  const margin = { top: 12, right: 14, bottom: 50, left: 54 };
  const plotW = width - margin.left - margin.right;
  const plotH = height - margin.top - margin.bottom;

  const lo = binEdges[0];
  const hi = binEdges[binEdges.length - 1];
  const maxCount = Math.max(...counts, 1);
  const sx = (v: number) => ((v - lo) / (hi - lo)) * plotW;
  const sy = (v: number) => plotH - (v / maxCount) * plotH;
  const xTicks = niceTicks(lo, hi, 6);
  const yTicks = niceTicks(0, maxCount, 4);
  const total = counts.reduce((a, b) => a + b, 0);

  return (
    <div>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        width="100%"
        style={{ maxWidth: width, height: "auto" }}
        role="img"
        aria-labelledby={titleId}
      >
        <title id={titleId}>
          {`Histogram of ${xLabel} over ${total} compounds, ranging from ${fmt(lo, 2)} to ${fmt(hi, 2)}.`}
        </title>
        <g transform={`translate(${margin.left},${margin.top})`}>
          {yTicks.map((t) => (
            <line key={t} x1={0} y1={sy(t)} x2={plotW} y2={sy(t)} stroke={AXIS} strokeOpacity={0.3} />
          ))}

          {counts.map((count, i) => {
            const x0 = sx(binEdges[i]);
            const x1 = sx(binEdges[i + 1]);
            return (
              <rect
                key={i}
                x={x0 + 0.5}
                y={sy(count)}
                width={Math.max(x1 - x0 - 1, 0.8)}
                height={plotH - sy(count)}
                fill={color}
                fillOpacity={hover === i ? 0.95 : 0.6}
                onMouseEnter={() => setHover(i)}
                onMouseLeave={() => setHover(null)}
              />
            );
          })}

          {markers?.map((marker) => (
            <g key={marker.label}>
              <line
                x1={sx(marker.value)}
                y1={0}
                x2={sx(marker.value)}
                y2={plotH}
                stroke={marker.color ?? "var(--color-warn)"}
                strokeWidth={1.5}
                strokeDasharray="4 3"
              />
              <text
                x={sx(marker.value) + 4}
                y={10}
                fontSize={10}
                fill={marker.color ?? "var(--color-warn)"}
              >
                {marker.label}
              </text>
            </g>
          ))}

          <line x1={0} y1={plotH} x2={plotW} y2={plotH} stroke={AXIS} strokeWidth={1.25} />
          <line x1={0} y1={0} x2={0} y2={plotH} stroke={AXIS} strokeWidth={1.25} />

          {xTicks.map((t) => (
            <text
              key={t}
              x={sx(t)}
              y={plotH + 16}
              textAnchor="middle"
              fontSize={10.5}
              fill={TICK_TEXT}
              fontFamily="var(--font-mono)"
            >
              {t}
            </text>
          ))}
          {yTicks.map((t) => (
            <text
              key={t}
              x={-8}
              y={sy(t) + 3.5}
              textAnchor="end"
              fontSize={10.5}
              fill={TICK_TEXT}
              fontFamily="var(--font-mono)"
            >
              {fmtInt(t)}
            </text>
          ))}

          <text x={plotW / 2} y={plotH + 38} textAnchor="middle" fontSize={11.5} fill={LABEL_TEXT}>
            {xLabel}
          </text>
          <text
            transform={`translate(${-40},${plotH / 2}) rotate(-90)`}
            textAnchor="middle"
            fontSize={11.5}
            fill={LABEL_TEXT}
          >
            {yLabel}
          </text>
        </g>
      </svg>
      <p className="tabular mt-1 font-mono text-[11.5px] text-ink-dim" aria-live="polite">
        {hover !== null
          ? `Bin ${fmt(binEdges[hover], 2)} – ${fmt(binEdges[hover + 1], 2)}: ${fmtInt(counts[hover])} compounds`
          : `n = ${fmtInt(total)} compounds across ${counts.length} bins`}
      </p>
    </div>
  );
}

/* ====================================================================== */
/* Grouped / simple bar chart                                              */
/* ====================================================================== */

export interface BarDatum {
  label: string;
  value: number;
  color?: string;
  n?: number;
  note?: string;
}

export function BarChart({
  data,
  xLabel,
  yLabel,
  width = 560,
  height = 260,
  reference,
  valueDigits = 3,
}: {
  data: BarDatum[];
  xLabel?: string;
  yLabel: string;
  width?: number;
  height?: number;
  /** A horizontal reference line, e.g. the baseline error to beat. */
  reference?: { value: number; label: string };
  valueDigits?: number;
}) {
  const titleId = useId();
  const margin = { top: 18, right: 14, bottom: xLabel ? 64 : 52, left: 58 };
  const plotW = width - margin.left - margin.right;
  const plotH = height - margin.top - margin.bottom;

  const maxValue = Math.max(...data.map((d) => d.value), reference?.value ?? 0) * 1.15 || 1;
  const sy = (v: number) => plotH - (v / maxValue) * plotH;
  const bandWidth = plotW / Math.max(data.length, 1);
  const barWidth = Math.min(bandWidth * 0.62, 58);
  const yTicks = niceTicks(0, maxValue, 4);

  return (
    <div>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        width="100%"
        style={{ maxWidth: width, height: "auto" }}
        role="img"
        aria-labelledby={titleId}
      >
        <title id={titleId}>
          {`Bar chart of ${yLabel} across ${data.length} categories: ` +
            data.map((d) => `${d.label} ${fmt(d.value, valueDigits)}`).join(", ") +
            "."}
        </title>
        <g transform={`translate(${margin.left},${margin.top})`}>
          {yTicks.map((t) => (
            <line key={t} x1={0} y1={sy(t)} x2={plotW} y2={sy(t)} stroke={AXIS} strokeOpacity={0.3} />
          ))}

          {reference && (
            <g>
              <line
                x1={0}
                y1={sy(reference.value)}
                x2={plotW}
                y2={sy(reference.value)}
                stroke="var(--color-warn)"
                strokeWidth={1.5}
                strokeDasharray="5 4"
              />
              <text x={plotW - 2} y={sy(reference.value) - 5} textAnchor="end" fontSize={10} fill="var(--color-warn)">
                {reference.label}
              </text>
            </g>
          )}

          {data.map((d, i) => {
            const cx = i * bandWidth + bandWidth / 2;
            return (
              <g key={d.label}>
                <rect
                  x={cx - barWidth / 2}
                  y={sy(d.value)}
                  width={barWidth}
                  height={Math.max(plotH - sy(d.value), 1)}
                  fill={d.color ?? "var(--color-accent)"}
                  fillOpacity={0.78}
                  rx={2}
                />
                <text
                  x={cx}
                  y={sy(d.value) - 6}
                  textAnchor="middle"
                  fontSize={10.5}
                  fill="var(--color-ink)"
                  fontFamily="var(--font-mono)"
                >
                  {fmt(d.value, valueDigits)}
                </text>
                <text
                  x={cx}
                  y={plotH + 15}
                  textAnchor="middle"
                  fontSize={10.5}
                  fill={TICK_TEXT}
                >
                  {d.label.length > 14 ? `${d.label.slice(0, 13)}…` : d.label}
                </text>
                {d.n !== undefined && (
                  <text x={cx} y={plotH + 28} textAnchor="middle" fontSize={9.5} fill={TICK_TEXT}>
                    n={fmtInt(d.n)}
                  </text>
                )}
              </g>
            );
          })}

          <line x1={0} y1={plotH} x2={plotW} y2={plotH} stroke={AXIS} strokeWidth={1.25} />
          <line x1={0} y1={0} x2={0} y2={plotH} stroke={AXIS} strokeWidth={1.25} />

          {yTicks.map((t) => (
            <text
              key={t}
              x={-8}
              y={sy(t) + 3.5}
              textAnchor="end"
              fontSize={10.5}
              fill={TICK_TEXT}
              fontFamily="var(--font-mono)"
            >
              {fmt(t, t < 10 ? 2 : 0)}
            </text>
          ))}

          <text
            transform={`translate(${-44},${plotH / 2}) rotate(-90)`}
            textAnchor="middle"
            fontSize={11.5}
            fill={LABEL_TEXT}
          >
            {yLabel}
          </text>
          {xLabel && (
            <text x={plotW / 2} y={plotH + 50} textAnchor="middle" fontSize={11.5} fill={LABEL_TEXT}>
              {xLabel}
            </text>
          )}
        </g>
      </svg>
    </div>
  );
}

/* ====================================================================== */
/* Novelty-binned error with sample sizes                                  */
/* ====================================================================== */

export function NoveltyErrorChart({
  bins,
  width = 560,
  height = 280,
}: {
  bins: { label: string; n: number; mae?: number; bias?: number }[];
  width?: number;
  height?: number;
}) {
  const usable = bins.filter((b) => b.mae !== undefined);
  return (
    <BarChart
      data={usable.map((b) => ({
        label: b.label,
        value: b.mae as number,
        n: b.n,
        color: noveltyColor(b.label),
      }))}
      yLabel="Test MAE (log10 units)"
      xLabel="Max Tanimoto similarity to training set →"
      width={width}
      height={height}
    />
  );
}

/* ====================================================================== */
/* Residual distribution                                                   */
/* ====================================================================== */

export function ResidualChart({
  counts,
  binEdges,
  width = 560,
  height = 230,
}: {
  counts: number[];
  binEdges: number[];
  width?: number;
  height?: number;
}) {
  return (
    <HistogramChart
      counts={counts}
      binEdges={binEdges}
      xLabel="Residual: predicted − measured pIC50 (log10 units)"
      yLabel="Compounds"
      width={width}
      height={height}
      color="var(--color-cyan)"
      markers={[{ value: 0, label: "no error", color: "var(--color-ink-muted)" }]}
    />
  );
}

/* ====================================================================== */
/* Horizontal funnel                                                       */
/* ====================================================================== */

export function FunnelChart({
  steps,
}: {
  steps: { label: string; kept: number; dropped: number; reason: string }[];
}) {
  const maxKept = Math.max(...steps.map((s) => s.kept), 1);
  return (
    <ol className="space-y-2.5">
      {steps.map((step, i) => {
        const widthPct = (step.kept / maxKept) * 100;
        const droppedPct = (step.dropped / maxKept) * 100;
        return (
          <li key={i}>
            <div className="flex flex-wrap items-baseline justify-between gap-2">
              <p className="text-[12.5px] font-medium text-ink">
                <span className="mr-1.5 font-mono text-[11px] text-ink-dim">{i + 1}</span>
                {step.label}
              </p>
              <p className="tabular font-mono text-[11.5px] text-ink-muted">
                {fmtInt(step.kept)} kept
                {step.dropped > 0 && (
                  <span className="text-danger"> · −{fmtInt(step.dropped)}</span>
                )}
              </p>
            </div>
            <div className="mt-1 flex h-[18px] overflow-hidden rounded-sm bg-surface-2">
              <div
                className="h-full bg-accent/55"
                style={{ width: `${widthPct}%` }}
                aria-hidden="true"
              />
              <div
                className="h-full bg-danger/35"
                style={{ width: `${droppedPct}%` }}
                aria-hidden="true"
              />
            </div>
            <p className="mt-1 text-[11.5px] leading-snug text-ink-dim">{step.reason}</p>
          </li>
        );
      })}
    </ol>
  );
}

/* ====================================================================== */
/* Fingerprint bit vector                                                  */
/* ====================================================================== */

export function BitVector({
  onBits,
  nBits,
  columns = 64,
}: {
  onBits: number[];
  nBits: number;
  columns?: number;
}) {
  const onSet = useMemo(() => new Set(onBits), [onBits]);
  // Show a representative window rather than all 2048 cells: a 2048-cell grid
  // is visual noise, and the point is to make "sparse binary vector" concrete.
  const shown = Math.min(nBits, columns * 8);
  const cells = [];
  for (let i = 0; i < shown; i += 1) {
    cells.push(
      <rect
        key={i}
        x={(i % columns) * 7}
        y={Math.floor(i / columns) * 7}
        width={5.5}
        height={5.5}
        rx={1}
        fill={onSet.has(i) ? "var(--color-accent)" : "var(--color-surface-3)"}
      />,
    );
  }
  const shownOn = onBits.filter((b) => b < shown).length;
  return (
    <div>
      <svg
        viewBox={`0 0 ${columns * 7} ${Math.ceil(shown / columns) * 7}`}
        width="100%"
        role="img"
        aria-label={`Fingerprint bit vector: ${onBits.length} of ${nBits} bits are set. The first ${shown} bits are shown, of which ${shownOn} are set.`}
        style={{ height: "auto" }}
      >
        {cells}
      </svg>
      <p className="tabular mt-2 font-mono text-[11.5px] text-ink-dim">
        {fmtInt(onBits.length)} / {fmtInt(nBits)} bits set ({fmt((100 * onBits.length) / nBits, 1)}%
        occupancy) · showing bits 0–{shown - 1}
      </p>
    </div>
  );
}
