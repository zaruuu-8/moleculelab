/** Shared UI primitives: panels, stats, badges, states, figure captions. */

import type { ReactNode } from "react";

export function Panel({
  title,
  subtitle,
  children,
  actions,
  id,
  className = "",
}: {
  title?: string;
  subtitle?: string;
  children: ReactNode;
  actions?: ReactNode;
  id?: string;
  className?: string;
}) {
  return (
    // `min-w-0` is load-bearing, not cosmetic: a grid or flex item defaults to
    // `min-width: auto`, so a panel containing a wide table or chart refuses to
    // shrink below that content and pushes the whole page into horizontal
    // scroll on narrow screens. With min-width 0 the panel tracks its column
    // and the inner `.chart-scroll` wrapper does the scrolling instead.
    <section
      id={id}
      className={`min-w-0 rounded-lg border border-border bg-surface/80 backdrop-blur-sm ${className}`}
    >
      {(title || actions) && (
        <header className="flex flex-wrap items-start justify-between gap-3 border-b border-border px-5 py-4">
          <div className="min-w-0">
            {title && <h2 className="text-[15px] font-semibold text-ink">{title}</h2>}
            {subtitle && <p className="mt-1 text-[13px] leading-relaxed text-ink-muted">{subtitle}</p>}
          </div>
          {/*
            Not `shrink-0`: a header holding two control groups is wider than a
            phone, and refusing to shrink pushes the page into horizontal
            scroll. Wrapping is the correct behaviour — the controls drop onto
            their own line instead.
          */}
          {actions && (
            <div className="flex min-w-0 flex-wrap items-center gap-2">{actions}</div>
          )}
        </header>
      )}
      <div className="px-5 py-4">{children}</div>
    </section>
  );
}

export function Stat({
  label,
  value,
  unit,
  hint,
  tone = "default",
  size = "md",
}: {
  label: string;
  value: ReactNode;
  unit?: string;
  hint?: string;
  tone?: "default" | "accent" | "warn" | "muted";
  size?: "md" | "lg";
}) {
  const toneClass =
    tone === "accent"
      ? "text-accent-bright"
      : tone === "warn"
        ? "text-warn"
        : tone === "muted"
          ? "text-ink-muted"
          : "text-ink";
  return (
    <div className="min-w-0">
      <dt className="text-[11px] font-medium uppercase tracking-wider text-ink-dim">{label}</dt>
      <dd
        className={`tabular mt-1 font-mono font-semibold ${toneClass} ${
          size === "lg" ? "text-[26px] leading-tight" : "text-[19px] leading-tight"
        }`}
      >
        {value}
        {unit && <span className="ml-1 text-[12px] font-normal text-ink-dim">{unit}</span>}
      </dd>
      {hint && <p className="mt-1 text-[11.5px] leading-snug text-ink-dim">{hint}</p>}
    </div>
  );
}

export function Badge({
  children,
  tone = "default",
  mono = false,
}: {
  children: ReactNode;
  tone?: "default" | "accent" | "warn" | "danger" | "good" | "muted";
  mono?: boolean;
}) {
  const tones: Record<string, string> = {
    default: "border-border-bright bg-surface-2 text-ink-muted",
    accent: "border-accent-dim bg-accent/10 text-accent-bright",
    warn: "border-warn-dim bg-warn/10 text-warn",
    danger: "border-danger/40 bg-danger/10 text-danger",
    good: "border-good/40 bg-good/10 text-good",
    muted: "border-border bg-surface text-ink-dim",
  };
  return (
    <span
      className={`inline-flex items-center gap-1 rounded border px-2 py-[2px] text-[11px] font-medium ${
        tones[tone]
      } ${mono ? "font-mono" : ""}`}
    >
      {children}
    </span>
  );
}

/**
 * A caveat. Amber is reserved for this component and the novelty warnings —
 * never used decoratively, so its presence always means "read this".
 */
export function Limitation({ children, title }: { children: ReactNode; title?: string }) {
  return (
    <div className="rounded-md border border-warn-dim bg-warn/[0.06] px-4 py-3">
      <p className="flex items-center gap-2 text-[11px] font-semibold uppercase tracking-wider text-warn">
        <svg width="13" height="13" viewBox="0 0 16 16" aria-hidden="true" fill="currentColor">
          <path d="M8 1.5 15 14H1L8 1.5Zm0 3.8-4 7.2h8L8 5.3ZM7.3 7h1.4v3H7.3V7Zm0 3.8h1.4v1.3H7.3v-1.3Z" />
        </svg>
        {title ?? "Limitation"}
      </p>
      <div className="mt-1.5 text-[13px] leading-relaxed text-ink-muted">{children}</div>
    </div>
  );
}

export function FigureCaption({
  label,
  children,
  source,
}: {
  label: string;
  children: ReactNode;
  source?: string;
}) {
  return (
    <figcaption className="mt-3 border-t border-border pt-2.5 text-[12px] leading-relaxed text-ink-muted">
      <span className="font-semibold text-ink-muted">{label}.</span> {children}
      {source && (
        <span className="mt-1 block font-mono text-[11px] text-ink-dim">Source: {source}</span>
      )}
    </figcaption>
  );
}

export function Loading({ label }: { label: string }) {
  return (
    <div
      className="flex min-h-[200px] flex-col items-center justify-center gap-3 text-ink-muted"
      role="status"
      aria-live="polite"
    >
      <svg width="28" height="28" viewBox="0 0 38 38" aria-hidden="true">
        <circle
          cx="19"
          cy="19"
          r="15"
          fill="none"
          stroke="var(--color-border-bright)"
          strokeWidth="3"
        />
        <path
          d="M19 4a15 15 0 0 1 15 15"
          fill="none"
          stroke="var(--color-accent)"
          strokeWidth="3"
          strokeLinecap="round"
        >
          <animateTransform
            attributeName="transform"
            type="rotate"
            from="0 19 19"
            to="360 19 19"
            dur="0.9s"
            repeatCount="indefinite"
          />
        </path>
      </svg>
      <p className="text-[13px]">{label}</p>
    </div>
  );
}

export function ErrorState({
  title,
  detail,
  onRetry,
  hint,
}: {
  title: string;
  detail: string;
  onRetry?: () => void;
  hint?: string;
}) {
  return (
    <div className="rounded-lg border border-danger/40 bg-danger/[0.06] px-5 py-4" role="alert">
      <h3 className="text-[14px] font-semibold text-danger">{title}</h3>
      <p className="mt-1.5 text-[13px] leading-relaxed text-ink-muted">{detail}</p>
      {hint && <p className="mt-2 font-mono text-[12px] text-ink-dim">{hint}</p>}
      {onRetry && (
        <button
          type="button"
          onClick={onRetry}
          className="mt-3 rounded border border-border-bright bg-surface-2 px-3 py-1.5 text-[12px] font-medium text-ink transition-colors hover:border-accent-dim hover:text-accent-bright"
        >
          Retry
        </button>
      )}
    </div>
  );
}

export function EmptyState({ title, detail }: { title: string; detail: string }) {
  return (
    <div className="flex min-h-[160px] flex-col items-center justify-center gap-2 rounded-md border border-dashed border-border px-6 py-8 text-center">
      <p className="text-[13.5px] font-medium text-ink-muted">{title}</p>
      <p className="max-w-md text-[12.5px] leading-relaxed text-ink-dim">{detail}</p>
    </div>
  );
}

/** Molecular depiction. Always white-backed; alt text describes the molecule. */
export function Molecule({
  svg,
  alt,
  className = "",
}: {
  svg: string;
  alt: string;
  className?: string;
}) {
  if (!svg) {
    return (
      <div
        className={`flex items-center justify-center rounded-md bg-surface-2 text-[11px] text-ink-dim ${className}`}
        style={{ minHeight: 100 }}
      >
        no depiction
      </div>
    );
  }
  return (
    <div
      className={`mol-svg ${className}`}
      role="img"
      aria-label={alt}
      dangerouslySetInnerHTML={{ __html: svg }}
    />
  );
}

export function Mono({ children, className = "" }: { children: ReactNode; className?: string }) {
  return (
    <code className={`font-mono text-[12px] break-all text-ink-muted ${className}`}>{children}</code>
  );
}

export function ExternalLink({ href, children }: { href: string; children: ReactNode }) {
  return (
    <a
      href={href}
      target="_blank"
      rel="noreferrer noopener"
      className="inline-flex items-center gap-1 text-accent transition-colors hover:text-accent-bright hover:underline"
    >
      {children}
      <svg width="10" height="10" viewBox="0 0 16 16" aria-hidden="true" fill="currentColor">
        <path d="M6 2h8v8h-2V5.4L6.7 10.7 5.3 9.3 10.6 4H6V2Z" />
        <path d="M2 4h3v2H4v6h6v-1h2v3H2V4Z" />
      </svg>
      <span className="sr-only"> (opens in a new tab)</span>
    </a>
  );
}

/** Accessible toggle group, keyboard-navigable via native radio semantics. */
export function Segmented<T extends string>({
  options,
  value,
  onChange,
  label,
}: {
  options: { value: T; label: string; hint?: string }[];
  value: T;
  onChange: (value: T) => void;
  label: string;
}) {
  return (
    <div role="radiogroup" aria-label={label} className="inline-flex rounded border border-border bg-surface p-[3px]">
      {options.map((option) => {
        const active = option.value === value;
        return (
          <button
            key={option.value}
            type="button"
            role="radio"
            aria-checked={active}
            title={option.hint}
            onClick={() => onChange(option.value)}
            className={`rounded px-2.5 py-1 text-[12px] font-medium transition-colors ${
              active
                ? "bg-accent/15 text-accent-bright"
                : "text-ink-dim hover:text-ink-muted"
            }`}
          >
            {option.label}
          </button>
        );
      })}
    </div>
  );
}
