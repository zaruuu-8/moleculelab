"""Metrics and error analysis.

Implemented directly from definitions (with a cross-check against
scikit-learn) because the whole project's credibility rests on these numbers,
and because the verification step requires recomputing metrics independently
from the exported prediction files.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, asdict
from typing import Any, Sequence

import numpy as np
from scipy import stats as scipy_stats

from . import config


@dataclass
class RegressionMetrics:
    """Regression performance in log10 units (pIC50)."""

    n: int
    mae: float          # mean absolute error, log10 units
    rmse: float         # root mean squared error, log10 units
    r2: float           # coefficient of determination
    spearman: float     # rank correlation
    spearman_p: float
    pearson: float
    bias: float         # mean signed error: positive = over-prediction
    median_abs_error: float

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def regression_metrics(
    y_true: Sequence[float], y_pred: Sequence[float]
) -> RegressionMetrics:
    """Compute all reported metrics for one set of predictions.

    R² is computed against the variance of *this* sample, i.e.
    1 - SS_res/SS_tot. On a scaffold-split test set whose potency variance is
    narrower than the training set's, that denominator shrinks and R² falls
    even when absolute errors are unchanged. That is why MAE and RMSE in log
    units are reported alongside it and treated as the primary numbers.
    """
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    if y_true.shape != y_pred.shape:
        raise ValueError(f"shape mismatch: {y_true.shape} vs {y_pred.shape}")
    n = int(y_true.size)
    if n == 0:
        raise ValueError("cannot compute metrics on an empty sample")

    residuals = y_pred - y_true
    mae = float(np.abs(residuals).mean())
    rmse = float(np.sqrt((residuals**2).mean()))
    ss_res = float((residuals**2).sum())
    ss_tot = float(((y_true - y_true.mean()) ** 2).sum())
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    # A correlation is undefined when either series is constant, which is
    # exactly what the median dummy produces. That is an expected, meaningful
    # state (the baseline has no ranking ability at all), so it is reported as
    # NaN rather than warned about.
    constant_tol = 1e-12
    if (
        n >= 3
        and float(np.std(y_true)) > constant_tol
        and float(np.std(y_pred)) > constant_tol
    ):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            spearman_result = scipy_stats.spearmanr(y_true, y_pred)
            spearman = float(spearman_result.statistic)
            spearman_p = float(spearman_result.pvalue)
            pearson = float(np.corrcoef(y_true, y_pred)[0, 1])
    else:
        spearman = spearman_p = pearson = float("nan")

    return RegressionMetrics(
        n=n,
        mae=round(mae, 4),
        rmse=round(rmse, 4),
        r2=round(r2, 4) if math.isfinite(r2) else r2,
        spearman=round(spearman, 4) if math.isfinite(spearman) else spearman,
        spearman_p=spearman_p,
        pearson=round(pearson, 4) if math.isfinite(pearson) else pearson,
        bias=round(float(residuals.mean()), 4),
        median_abs_error=round(float(np.median(np.abs(residuals))), 4),
    )


def bootstrap_group_intervals(
    y_true: Sequence[float],
    y_pred: Sequence[float],
    groups: Sequence[str],
    n_resamples: int = 2000,
    alpha: float = 0.05,
    seed: int = config.MODEL_SEED,
) -> dict[str, Any]:
    """Confidence intervals by resampling whole scaffold groups.

    Resampling individual compounds would badly understate uncertainty: within
    one analogue series the errors are strongly correlated, so 50 analogues of
    one scaffold carry nowhere near 50 independent pieces of evidence. The
    scaffold group is the unit of independence, so it is the unit resampled.

    With few groups the interval is wide and asymmetric. That width is the
    honest message, so it is reported rather than smoothed.
    """
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    groups = np.asarray(groups)

    unique_groups = np.unique(groups)
    n_groups = unique_groups.size
    if n_groups < 3:
        return {
            "available": False,
            "reason": f"only {n_groups} scaffold group(s) in this sample; "
                      "a group bootstrap needs at least 3 to be meaningful",
            "n_groups": int(n_groups),
        }

    index_by_group = {g: np.flatnonzero(groups == g) for g in unique_groups}
    rng = np.random.default_rng(seed)
    maes: list[float] = []
    rmses: list[float] = []
    r2s: list[float] = []

    for _ in range(n_resamples):
        chosen = rng.choice(unique_groups, size=n_groups, replace=True)
        idx = np.concatenate([index_by_group[g] for g in chosen])
        residuals = y_pred[idx] - y_true[idx]
        maes.append(float(np.abs(residuals).mean()))
        rmses.append(float(np.sqrt((residuals**2).mean())))
        ss_tot = float(((y_true[idx] - y_true[idx].mean()) ** 2).sum())
        if ss_tot > 0:
            r2s.append(1.0 - float((residuals**2).sum()) / ss_tot)

    def interval(values: list[float]) -> dict[str, float] | None:
        if not values:
            return None
        lo, hi = np.percentile(values, [100 * alpha / 2, 100 * (1 - alpha / 2)])
        return {"low": round(float(lo), 4), "high": round(float(hi), 4)}

    return {
        "available": True,
        "method": "nonparametric bootstrap over scaffold groups",
        "n_groups": int(n_groups),
        "n_resamples": n_resamples,
        "confidence_level": round(1 - alpha, 3),
        "mae": interval(maes),
        "rmse": interval(rmses),
        "r2": interval(r2s),
        "note": (
            "Scaffold groups are resampled, not individual compounds, because errors "
            "within an analogue series are correlated. Intervals are wide when the "
            "number of independent groups is small."
        ),
    }


def errors_by_novelty_bin(
    y_true: Sequence[float],
    y_pred: Sequence[float],
    max_similarity: Sequence[float],
    bins: list[tuple[float, float, str]] | None = None,
) -> list[dict[str, Any]]:
    """Measured error as a function of distance from the training set.

    This is the empirical applicability domain. It replaces the hand-waving
    claim 'the model works on similar molecules' with a number per band.
    """
    bins = bins or config.NOVELTY_BINS
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    sims = np.asarray(max_similarity, dtype=np.float64)

    out: list[dict[str, Any]] = []
    for low, high, label in bins:
        mask = (sims >= low) & (sims < high)
        count = int(mask.sum())
        entry: dict[str, Any] = {
            "bin_low": low,
            "bin_high": high if high <= 1.0 else 1.0,
            "label": label,
            "n": count,
        }
        if count >= 2:
            residuals = y_pred[mask] - y_true[mask]
            entry.update(
                {
                    "mae": round(float(np.abs(residuals).mean()), 4),
                    "rmse": round(float(np.sqrt((residuals**2).mean())), 4),
                    "bias": round(float(residuals.mean()), 4),
                    "mean_measured_pic50": round(float(y_true[mask].mean()), 4),
                }
            )
        else:
            entry["note"] = "too few compounds in this band to report an error"
        out.append(entry)
    return out


def compare_to_baseline(
    model_metrics: RegressionMetrics, baseline_metrics: RegressionMetrics
) -> dict[str, Any]:
    """State plainly whether the model beat the trivial predictor.

    A dummy that always predicts the training median has R² ~0 by construction.
    Its MAE is the number to beat: that is 'how wrong you are if you ignore the
    chemistry entirely'.
    """
    mae_reduction = baseline_metrics.mae - model_metrics.mae
    return {
        "baseline_mae": baseline_metrics.mae,
        "model_mae": model_metrics.mae,
        "mae_reduction_log_units": round(mae_reduction, 4),
        "mae_relative_reduction": round(mae_reduction / baseline_metrics.mae, 4)
        if baseline_metrics.mae > 0
        else None,
        "beats_baseline": bool(model_metrics.mae < baseline_metrics.mae),
        "interpretation": (
            f"The model's typical error is {model_metrics.mae:.3f} log units versus "
            f"{baseline_metrics.mae:.3f} for always predicting the training median — "
            f"a reduction of {mae_reduction:.3f} log units "
            f"({'' if mae_reduction > 0 else 'NO IMPROVEMENT; '}"
            f"a factor of {10 ** model_metrics.mae:.1f}x typical error in IC50 terms)."
        ),
    }


def residual_summary(y_true: Sequence[float], y_pred: Sequence[float]) -> dict[str, Any]:
    """Residual distribution shape, for the diagnostic chart."""
    residuals = np.asarray(y_pred, dtype=np.float64) - np.asarray(y_true, dtype=np.float64)
    hist, edges = np.histogram(residuals, bins=24)
    return {
        "mean": round(float(residuals.mean()), 4),
        "std": round(float(residuals.std(ddof=1)), 4) if residuals.size > 1 else None,
        "skew": round(float(scipy_stats.skew(residuals)), 4) if residuals.size > 2 else None,
        "percentiles": {
            str(p): round(float(np.percentile(residuals, p)), 4)
            for p in (1, 5, 25, 50, 75, 95, 99)
        },
        "fraction_within_0.5_log": round(float((np.abs(residuals) <= 0.5).mean()), 4),
        "fraction_within_1.0_log": round(float((np.abs(residuals) <= 1.0).mean()), 4),
        "histogram": {
            "counts": [int(c) for c in hist],
            "bin_edges": [round(float(e), 4) for e in edges],
        },
    }
