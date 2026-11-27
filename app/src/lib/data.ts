/** Bundle loading and the live API client. */

import type { ApiError, BundleSet, HealthResponse, PredictResponse } from "./types";

const BASE = import.meta.env.BASE_URL ?? "./";

/** Where the FastAPI service lives. Overridable at build time. */
export const API_BASE: string =
  (import.meta.env.VITE_API_BASE as string | undefined) ?? "http://localhost:8000";

async function loadJson<T>(name: string): Promise<T> {
  const url = `${BASE}data/${name}`;
  const response = await fetch(url);
  if (!response.ok) {
    throw new Error(
      `Could not load ${name} (HTTP ${response.status}). Run \`make bundle\` to generate the data bundles.`,
    );
  }
  return (await response.json()) as T;
}

export async function loadBundles(): Promise<BundleSet> {
  const [manifest, pipeline, dataset, models, predictions, examples] = await Promise.all([
    loadJson<BundleSet["manifest"]>("manifest.json"),
    loadJson<BundleSet["pipeline"]>("pipeline.json"),
    loadJson<BundleSet["dataset"]>("dataset.json"),
    loadJson<BundleSet["models"]>("models.json"),
    loadJson<BundleSet["predictions"]>("predictions.json"),
    loadJson<BundleSet["examples"]>("examples.json"),
  ]);
  return { manifest, pipeline, dataset, models, predictions, examples };
}

/**
 * Health probe. A failure here is not an error state to shout about: it just
 * means the optional prediction service is not running, and the dashboard is
 * fully usable without it.
 */
export async function checkHealth(signal?: AbortSignal): Promise<HealthResponse | null> {
  try {
    const response = await fetch(`${API_BASE}/api/health`, { signal });
    if (!response.ok) return null;
    return (await response.json()) as HealthResponse;
  } catch {
    return null;
  }
}

export class PredictionError extends Error {
  readonly payload: ApiError;
  constructor(payload: ApiError) {
    super(payload.detail);
    this.name = "PredictionError";
    this.payload = payload;
  }
}

export async function predict(smiles: string, signal?: AbortSignal): Promise<PredictResponse> {
  const response = await fetch(`${API_BASE}/api/predict`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ smiles }),
    signal,
  });

  if (!response.ok) {
    let payload: ApiError;
    try {
      const body = await response.json();
      payload =
        typeof body === "object" && body !== null && "detail" in body
          ? (body as ApiError)
          : { error: "request_failed", detail: JSON.stringify(body), kind: "request" };
      if (!payload.kind) payload.kind = "request";
      if (!payload.error) payload.error = `http_${response.status}`;
    } catch {
      payload = {
        error: `http_${response.status}`,
        detail: `The service returned HTTP ${response.status}.`,
        kind: "service",
      };
    }
    throw new PredictionError(payload);
  }

  return (await response.json()) as PredictResponse;
}

/* ---------------- formatting helpers ---------------- */

export function fmt(value: number | null | undefined, digits = 3): string {
  if (value === null || value === undefined || !Number.isFinite(value)) return "—";
  return value.toFixed(digits);
}

export function fmtInt(value: number | null | undefined): string {
  if (value === null || value === undefined || !Number.isFinite(value)) return "—";
  return value.toLocaleString("en-US");
}

export function fmtPct(value: number | null | undefined, digits = 1): string {
  if (value === null || value === undefined || !Number.isFinite(value)) return "—";
  return `${(100 * value).toFixed(digits)}%`;
}

/** Nanomolar with a sensible unit, for indicative display alongside pIC50. */
export function fmtConcentration(nM: number | null | undefined): string {
  if (nM === null || nM === undefined || !Number.isFinite(nM)) return "—";
  if (nM < 1) return `${(nM * 1000).toPrecision(3)} pM`;
  if (nM < 1000) return `${nM.toPrecision(3)} nM`;
  if (nM < 1e6) return `${(nM / 1000).toPrecision(3)} µM`;
  return `${(nM / 1e6).toPrecision(3)} mM`;
}

export function truncate(text: string, length = 44): string {
  return text.length <= length ? text : `${text.slice(0, length - 1)}…`;
}

/** Colour for a novelty band. Ordered dim -> bright as chemistry gets closer. */
export function noveltyColor(label: string): string {
  switch (label) {
    case "very novel":
      return "var(--color-danger)";
    case "novel":
      return "var(--color-warn)";
    case "related":
      return "#a3b3cc";
    case "close analogue":
      return "var(--color-cyan)";
    case "near-duplicate":
      return "var(--color-accent)";
    default:
      return "var(--color-ink-dim)";
  }
}

export function splitColor(split: string): string {
  switch (split) {
    case "train":
      return "var(--color-ink-dim)";
    case "valid":
      return "var(--color-cyan)";
    case "test":
      return "var(--color-accent)";
    default:
      return "var(--color-ink-muted)";
  }
}

/**
 * Human-readable release label.
 *
 * ChEMBL's own release string is already self-prefixed ("ChEMBL_37"), so
 * concatenating the database name produces "ChEMBL ChEMBL_37". Normalise the
 * underscore and avoid repeating the prefix.
 */
export function releaseLabel(database: string, release: string): string {
  const pretty = release.replace(/_/g, " ");
  return pretty.toLowerCase().startsWith(database.toLowerCase())
    ? pretty
    : `${database} ${pretty}`;
}
