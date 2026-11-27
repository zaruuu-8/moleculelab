/**
 * Pipeline Studio: the signature view.
 *
 * An accessible SVG directed graph driven entirely by pipeline.json, which is
 * generated from the run manifest. Every count on a node was measured by the
 * pipeline; nothing here is typed in by hand.
 *
 * Deliberate choices:
 *   * Hand-built SVG rather than React Flow. The graph is a fixed, authored
 *     topology, not a user-editable canvas, so a drag-and-drop engine would
 *     add a large dependency and take away control of focus order and
 *     keyboard semantics.
 *   * Nodes are real <button> elements inside a <g>, so Tab reaches each one
 *     and Enter/Space opens it, with no custom key handling.
 *   * Edges never animate. A cached analysis showing a flowing animation is a
 *     lie about what the machine is doing; status text says "computed
 *     snapshot" instead.
 *   * A linear list alternative is rendered alongside for keyboard and narrow
 *     screens, carrying the same information.
 */

import { useState } from "react";
import type { Pipeline, PipelineNode } from "../lib/types";
import { fmtInt } from "../lib/data";
import { Badge, Mono, Segmented } from "./ui";

const NODE_W = 232;
const NODE_H = 96;

/** Authored layout. Positions are design decisions, not data. */
const LAYOUT: Record<string, { x: number; y: number }> = {
  chembl: { x: 24, y: 20 },
  assay_filter: { x: 320, y: 20 },
  curation: { x: 616, y: 20 },
  features: { x: 616, y: 168 },
  splits: { x: 616, y: 316 },
  models: { x: 320, y: 316 },
  evaluation: { x: 24, y: 316 },
  prediction: { x: 24, y: 464 },
};

const CANVAS_W = 880;
const CANVAS_H = 584;

const STAGE_COLOR: Record<string, string> = {
  source: "var(--color-ink-dim)",
  curation: "var(--color-cyan)",
  features: "var(--color-accent)",
  splits: "var(--color-warn)",
  modelling: "var(--color-accent)",
  evaluation: "var(--color-accent-bright)",
  inference: "var(--color-good)",
};

function statusTone(status: string): "accent" | "warn" | "good" | "muted" {
  if (status === "live") return "good";
  if (status === "frozen") return "warn";
  if (status.includes("snapshot")) return "muted";
  return "accent";
}

function edgePath(from: string, to: string): string {
  const a = LAYOUT[from];
  const b = LAYOUT[to];
  if (!a || !b) return "";

  const ax = a.x + NODE_W / 2;
  const ay = a.y + NODE_H / 2;
  const bx = b.x + NODE_W / 2;
  const by = b.y + NODE_H / 2;

  // Vertical drop between stacked nodes.
  if (Math.abs(ax - bx) < 4) {
    return `M ${ax} ${a.y + NODE_H} L ${bx} ${b.y}`;
  }
  // Horizontal run in the same row.
  if (Math.abs(ay - by) < 4) {
    const startX = ax < bx ? a.x + NODE_W : a.x;
    const endX = ax < bx ? b.x : b.x + NODE_W;
    return `M ${startX} ${ay} L ${endX} ${by}`;
  }
  // Elbow for the remaining cases.
  const startX = ax < bx ? a.x + NODE_W : a.x;
  const endX = ax < bx ? b.x : b.x + NODE_W;
  const midX = (startX + endX) / 2;
  return `M ${startX} ${ay} L ${midX} ${ay} L ${midX} ${by} L ${endX} ${by}`;
}

function edgeMidpoint(from: string, to: string): { x: number; y: number } {
  const a = LAYOUT[from];
  const b = LAYOUT[to];
  if (!a || !b) return { x: 0, y: 0 };
  return {
    x: (a.x + b.x) / 2 + NODE_W / 2,
    y: (a.y + b.y) / 2 + NODE_H / 2,
  };
}

export function PipelineGraph({
  pipeline,
  onOpenDetail,
}: {
  pipeline: Pipeline;
  onOpenDetail: (view: string) => void;
}) {
  const [selectedId, setSelectedId] = useState<string>(pipeline.nodes[0]?.id ?? "");
  const [mode, setMode] = useState<"graph" | "list">("graph");
  const selected = pipeline.nodes.find((n) => n.id === selectedId) ?? pipeline.nodes[0];

  return (
    <div>
      <div className="mb-3 flex flex-wrap items-center justify-between gap-3">
        <Segmented
          label="Pipeline display mode"
          value={mode}
          onChange={setMode}
          options={[
            { value: "graph", label: "Graph", hint: "Interactive SVG workflow map" },
            { value: "list", label: "Linear list", hint: "Same stages as an ordered list" },
          ]}
        />
        <p className="text-[11.5px] text-ink-dim">
          Driven by{" "}
          <Mono>
            artifacts/{pipeline.run_id.slice(0, 18)}…/run_manifest.json
          </Mono>
        </p>
      </div>

      <div className="grid gap-4 lg:grid-cols-[minmax(0,1.45fr)_minmax(0,1fr)]">
        {mode === "graph" ? (
          <div className="chart-scroll rounded-lg border border-border bg-canvas/60 p-1">
            <svg
              viewBox={`0 0 ${CANVAS_W} ${CANVAS_H}`}
              width="100%"
              style={{ minWidth: 660, height: "auto" }}
              aria-label="Analysis workflow graph. Each stage is a focusable button; activate one to see its measured counts, parameters and evidence."
            >
              <defs>
                <marker
                  id="arrow"
                  viewBox="0 0 10 10"
                  refX="9"
                  refY="5"
                  markerWidth="6"
                  markerHeight="6"
                  orient="auto-start-reverse"
                >
                  <path d="M 0 0 L 10 5 L 0 10 z" fill="var(--color-border-bright)" />
                </marker>
              </defs>

              {/* Edges first, so nodes sit on top. */}
              {pipeline.edges.map((edge) => {
                const active = edge.from === selectedId || edge.to === selectedId;
                const mid = edgeMidpoint(edge.from, edge.to);
                return (
                  <g key={`${edge.from}-${edge.to}`}>
                    <path
                      d={edgePath(edge.from, edge.to)}
                      fill="none"
                      stroke={active ? "var(--color-accent)" : "var(--color-border-bright)"}
                      strokeWidth={active ? 2 : 1.4}
                      markerEnd="url(#arrow)"
                    />
                    <text
                      x={mid.x}
                      y={mid.y - 5}
                      textAnchor="middle"
                      fontSize={9.5}
                      fill={active ? "var(--color-accent)" : "var(--color-ink-dim)"}
                      style={{ paintOrder: "stroke", stroke: "var(--color-canvas)", strokeWidth: 4 }}
                    >
                      {edge.label}
                    </text>
                  </g>
                );
              })}

              {pipeline.nodes.map((node, index) => {
                const position = LAYOUT[node.id];
                if (!position) return null;
                const active = node.id === selectedId;
                const accent = STAGE_COLOR[node.stage] ?? "var(--color-accent)";
                return (
                  <g key={node.id} transform={`translate(${position.x},${position.y})`}>
                    <foreignObject width={NODE_W} height={NODE_H}>
                      <button
                        type="button"
                        onClick={() => setSelectedId(node.id)}
                        aria-pressed={active}
                        className="h-full w-full cursor-pointer rounded-md border p-2.5 text-left transition-colors"
                        style={{
                          borderColor: active ? accent : "var(--color-border)",
                          background: active ? "var(--color-surface-2)" : "var(--color-surface)",
                          boxShadow: active ? `0 0 0 1px ${accent}` : "none",
                        }}
                      >
                        <span className="flex items-start justify-between gap-1.5">
                          <span className="text-[10px] font-mono text-ink-dim">
                            {String(index + 1).padStart(2, "0")}
                          </span>
                          <span
                            className="rounded px-1.5 py-[1px] text-[9px] font-medium uppercase tracking-wide"
                            style={{
                              color: accent,
                              background: "color-mix(in srgb, currentColor 12%, transparent)",
                            }}
                          >
                            {node.status}
                          </span>
                        </span>
                        <span className="mt-0.5 block text-[12.5px] font-semibold leading-tight text-ink">
                          {node.label}
                        </span>
                        <span className="tabular mt-1 block font-mono text-[15px] font-semibold leading-none" style={{ color: accent }}>
                          {fmtInt(node.primary_count)}
                        </span>
                        <span className="mt-0.5 block text-[9.5px] leading-tight text-ink-dim">
                          {node.primary_unit}
                        </span>
                      </button>
                    </foreignObject>
                  </g>
                );
              })}
            </svg>
          </div>
        ) : (
          <ol className="space-y-2">
            {pipeline.nodes.map((node, index) => {
              const active = node.id === selectedId;
              const accent = STAGE_COLOR[node.stage] ?? "var(--color-accent)";
              return (
                <li key={node.id}>
                  <button
                    type="button"
                    onClick={() => setSelectedId(node.id)}
                    aria-pressed={active}
                    className="flex w-full items-center gap-3 rounded-md border px-3 py-2.5 text-left transition-colors"
                    style={{
                      borderColor: active ? accent : "var(--color-border)",
                      background: active ? "var(--color-surface-2)" : "var(--color-surface)",
                    }}
                  >
                    <span className="font-mono text-[11px] text-ink-dim">
                      {String(index + 1).padStart(2, "0")}
                    </span>
                    <span className="min-w-0 flex-1">
                      <span className="block text-[13px] font-medium text-ink">{node.label}</span>
                      <span className="block text-[11.5px] text-ink-dim">
                        {fmtInt(node.primary_count)} {node.primary_unit} · {node.status}
                      </span>
                    </span>
                  </button>
                </li>
              );
            })}
          </ol>
        )}

        {selected && <NodeDetail node={selected} onOpenDetail={onOpenDetail} />}
      </div>

      <p className="mt-3 text-[12px] leading-relaxed text-ink-dim">{pipeline.note}</p>
    </div>
  );
}

function NodeDetail({
  node,
  onOpenDetail,
}: {
  node: PipelineNode;
  onOpenDetail: (view: string) => void;
}) {
  const accent = STAGE_COLOR[node.stage] ?? "var(--color-accent)";
  return (
    <aside
      className="rounded-lg border border-border bg-surface-2/60 p-4"
      aria-live="polite"
      aria-label={`Details for pipeline stage ${node.label}`}
    >
      <div className="flex items-start justify-between gap-2">
        <div>
          <p className="text-[10px] font-medium uppercase tracking-wider" style={{ color: accent }}>
            {node.stage}
          </p>
          <h3 className="mt-0.5 text-[15px] font-semibold text-ink">{node.label}</h3>
        </div>
        <Badge tone={statusTone(node.status)}>{node.status}</Badge>
      </div>

      <p className="tabular mt-3 font-mono text-[24px] font-semibold leading-none" style={{ color: accent }}>
        {fmtInt(node.primary_count)}
      </p>
      <p className="mt-1 text-[12px] text-ink-muted">{node.primary_unit}</p>

      {node.secondary.length > 0 && (
        <dl className="mt-3 space-y-1.5 border-t border-border pt-3">
          {node.secondary.map((item) => (
            <div key={item.label} className="flex items-baseline justify-between gap-3">
              <dt className="text-[11.5px] text-ink-dim">{item.label}</dt>
              <dd className="tabular font-mono text-[12px] text-ink">
                {typeof item.value === "number" ? fmtInt(item.value) : item.value}
              </dd>
            </div>
          ))}
        </dl>
      )}

      <p className="mt-3 border-t border-border pt-3 text-[12.5px] leading-relaxed text-ink-muted">
        {node.explanation}
      </p>

      {Object.keys(node.parameters).length > 0 && (
        <details className="mt-3 border-t border-border pt-3">
          <summary className="cursor-pointer text-[11.5px] font-medium text-ink-muted hover:text-ink">
            Parameters ({Object.keys(node.parameters).length})
          </summary>
          <dl className="mt-2 space-y-1">
            {Object.entries(node.parameters).map(([key, value]) => (
              <div key={key} className="flex items-baseline justify-between gap-3">
                <dt className="font-mono text-[11px] text-ink-dim">{key}</dt>
                <dd className="font-mono text-[11px] break-all text-right text-ink-muted">
                  {String(value)}
                </dd>
              </div>
            ))}
          </dl>
        </details>
      )}

      <div className="mt-4 flex flex-wrap items-center gap-2 border-t border-border pt-3">
        <button
          type="button"
          onClick={() => onOpenDetail(node.detail_view)}
          className="rounded border border-accent-dim bg-accent/10 px-3 py-1.5 text-[12px] font-medium text-accent-bright transition-colors hover:bg-accent/20"
        >
          Open the evidence →
        </button>
        <Mono className="text-[10.5px]">{node.evidence}</Mono>
      </div>
    </aside>
  );
}
