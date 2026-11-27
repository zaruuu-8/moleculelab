"""Model zoo and grouped-CV selection.

Every estimator is wrapped in a Pipeline so that any learned preprocessing
(scaling, variance filtering) is fitted inside the cross-validation fold and
never on data the fold is about to be scored on. That is the single most common
source of silent optimism in QSAR code.

See DECISIONS.md D8.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.neighbors import KNeighborsRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler

from . import config
from .evaluate import RegressionMetrics, regression_metrics


def _as_bool(X: np.ndarray) -> np.ndarray:
    """Cast a binary fingerprint matrix to bool for Jaccard distance."""
    return np.asarray(X, dtype=bool)


# --------------------------------------------------------------------------
# Estimator factories
# --------------------------------------------------------------------------


def build_estimator(name: str, params: dict[str, Any], seed: int = config.MODEL_SEED) -> Pipeline:
    """Construct one named estimator as a leak-safe Pipeline.

    Notes on the choices:

    * **dummy_median** — predicts the training median. The reference point that
      turns any R² into a meaningful claim.
    * **ridge** — linear in fingerprint bits. L2 is mandatory, not optional:
      with 2,048 correlated binary features and a few thousand samples, plain
      OLS is underdetermined. `with_mean=False` keeps the sparse binary matrix
      from being densified into a centred one.
    * **knn** — Jaccard distance on binary vectors is exactly 1 − Tanimoto, so
      this is a genuine chemical-similarity nearest-neighbour model and the
      most honest "lookup table" baseline. If a sophisticated model cannot beat
      it, the dataset is being memorised rather than learned.
    * **random_forest** — handles the non-linear, interaction-heavy structure of
      substructure features without needing feature scaling.
    * **hist_gbdt** — fast boosted trees; different bias/variance trade-off from
      the forest, so a useful second non-linear candidate.
    """
    if name == "dummy_median":
        return Pipeline([("model", DummyRegressor(strategy="median"))])

    if name == "ridge":
        return Pipeline(
            [
                ("scale", StandardScaler(with_mean=False)),
                ("model", Ridge(random_state=None, **params)),
            ]
        )

    if name == "knn":
        # metric='jaccard' on binary features == 1 - Tanimoto similarity.
        # sklearn wants an explicitly boolean matrix for jaccard, so cast here
        # rather than letting it emit a conversion warning per call. The cast is
        # lossless: the fingerprint is already 0/1.
        return Pipeline(
            [
                ("to_bool", FunctionTransformer(_as_bool, validate=False)),
                ("model", KNeighborsRegressor(metric="jaccard", algorithm="brute", **params)),
            ]
        )

    if name == "random_forest":
        return Pipeline(
            [
                (
                    "model",
                    RandomForestRegressor(
                        random_state=seed, n_jobs=-1, bootstrap=True, **params
                    ),
                )
            ]
        )

    if name == "hist_gbdt":
        return Pipeline([("model", HistGradientBoostingRegressor(random_state=seed, **params))])

    raise ValueError(f"unknown estimator: {name!r}")


def param_grid(name: str) -> list[dict[str, Any]]:
    """Expand a named grid into explicit parameter dictionaries."""
    grid = config.MODEL_GRIDS.get(name)
    if not grid:
        return [{}]
    keys = sorted(grid)
    return [dict(zip(keys, values)) for values in itertools.product(*(grid[k] for k in keys))]


# --------------------------------------------------------------------------
# Grouped cross-validated selection
# --------------------------------------------------------------------------


@dataclass
class CVResult:
    model: str
    params: dict[str, Any]
    fold_mae: list[float]
    fold_rmse: list[float]
    fold_r2: list[float]
    mean_mae: float
    std_mae: float
    mean_rmse: float
    mean_r2: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "model": self.model,
            "params": self.params,
            "mean_mae": round(self.mean_mae, 4),
            "std_mae": round(self.std_mae, 4),
            "mean_rmse": round(self.mean_rmse, 4),
            "mean_r2": round(self.mean_r2, 4),
            "fold_mae": [round(v, 4) for v in self.fold_mae],
            "n_folds": len(self.fold_mae),
        }


def cross_validate_grouped(
    name: str,
    params: dict[str, Any],
    X: np.ndarray,
    y: np.ndarray,
    folds: Sequence[tuple[np.ndarray, np.ndarray]],
    seed: int = config.MODEL_SEED,
) -> CVResult:
    """Score one configuration over scaffold-grouped folds.

    The estimator is rebuilt and refitted inside every fold. Nothing — not the
    scaler, not the imputer, not a feature selector — sees the held-out fold.
    """
    fold_mae: list[float] = []
    fold_rmse: list[float] = []
    fold_r2: list[float] = []

    for train_idx, test_idx in folds:
        if test_idx.size == 0 or train_idx.size == 0:
            continue
        estimator = build_estimator(name, params, seed=seed)
        estimator.fit(X[train_idx], y[train_idx])
        predictions = estimator.predict(X[test_idx])
        metrics = regression_metrics(y[test_idx], predictions)
        fold_mae.append(metrics.mae)
        fold_rmse.append(metrics.rmse)
        if isinstance(metrics.r2, float) and np.isfinite(metrics.r2):
            fold_r2.append(metrics.r2)

    return CVResult(
        model=name,
        params=params,
        fold_mae=fold_mae,
        fold_rmse=fold_rmse,
        fold_r2=fold_r2,
        mean_mae=float(np.mean(fold_mae)) if fold_mae else float("nan"),
        std_mae=float(np.std(fold_mae, ddof=1)) if len(fold_mae) > 1 else 0.0,
        mean_rmse=float(np.mean(fold_rmse)) if fold_rmse else float("nan"),
        mean_r2=float(np.mean(fold_r2)) if fold_r2 else float("nan"),
    )


@dataclass
class SelectionReport:
    """Everything that happened during model selection, for the Model Arena."""

    all_results: list[dict[str, Any]] = field(default_factory=list)
    best_per_model: dict[str, dict[str, Any]] = field(default_factory=dict)
    selected_model: str = ""
    selected_params: dict[str, Any] = field(default_factory=dict)
    selection_metric: str = "grouped-CV mean MAE (log10 units)"
    n_folds: int = 0
    n_configurations: int = 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "selection_metric": self.selection_metric,
            "n_folds": self.n_folds,
            "n_configurations": self.n_configurations,
            "selected_model": self.selected_model,
            "selected_params": self.selected_params,
            "best_per_model": self.best_per_model,
            "all_results": self.all_results,
            "note": (
                "Selection used scaffold-grouped CV on the training split only. "
                "The test split was not touched during selection."
            ),
        }


def select_model(
    X: np.ndarray,
    y: np.ndarray,
    folds: Sequence[tuple[np.ndarray, np.ndarray]],
    model_names: Iterable[str] = ("dummy_median", "ridge", "knn", "random_forest", "hist_gbdt"),
    seed: int = config.MODEL_SEED,
    verbose: bool = True,
) -> SelectionReport:
    """Grid-search every model family under grouped CV and pick the best.

    Selection criterion is mean MAE in log units, not R². MAE is on the scale
    of the quantity ('typically wrong by X log units'), is robust to the few
    extreme-potency compounds, and does not move around when the variance of a
    fold changes.
    """
    report = SelectionReport(n_folds=len(folds))
    best_overall: tuple[float, str, dict[str, Any]] | None = None

    for name in model_names:
        best_for_model: tuple[float, CVResult] | None = None
        for params in param_grid(name):
            result = cross_validate_grouped(name, params, X, y, folds, seed=seed)
            report.all_results.append(result.to_dict())
            report.n_configurations += 1
            if verbose:
                print(
                    f"  {name:<16} {str(params):<58} CV MAE = {result.mean_mae:.4f}",
                    flush=True,
                )
            if np.isfinite(result.mean_mae) and (
                best_for_model is None or result.mean_mae < best_for_model[0]
            ):
                best_for_model = (result.mean_mae, result)

        if best_for_model is not None:
            report.best_per_model[name] = best_for_model[1].to_dict()
            # The dummy is a reference point, never a selectable model.
            if name != "dummy_median" and (
                best_overall is None or best_for_model[0] < best_overall[0]
            ):
                best_overall = (best_for_model[0], name, best_for_model[1].params)

    if best_overall is None:
        raise RuntimeError("no model produced a finite CV score")

    report.selected_model = best_overall[1]
    report.selected_params = best_overall[2]
    return report


def fit_final(
    name: str,
    params: dict[str, Any],
    X: np.ndarray,
    y: np.ndarray,
    seed: int = config.MODEL_SEED,
) -> Pipeline:
    """Refit the selected configuration on the full training split."""
    estimator = build_estimator(name, params, seed=seed)
    estimator.fit(X, y)
    return estimator
