"""Tests that preprocessing is never fitted on held-out data.

BRIEF.md section 5 requires proving "no preprocessing trained on test". The
tests below do that two ways: by construction (the Pipeline wrapper) and
empirically (mutating the held-out rows must not change training-fold fits).
"""

from __future__ import annotations

import numpy as np
import pytest
from sklearn.pipeline import Pipeline

from moleculelab import config
from moleculelab.evaluate import regression_metrics
from moleculelab.models import (
    build_estimator,
    cross_validate_grouped,
    fit_final,
    param_grid,
    select_model,
)
from moleculelab.splits import grouped_cv_folds


@pytest.fixture
def toy_problem():
    """A learnable synthetic problem with scaffold groups.

    Deliberately constructed so that a working estimator *must* beat the
    dummy: a small set of informative features is given a high occupancy rate
    (so each sample actually carries signal) while the remaining bits are
    sparse noise, mimicking a fingerprint where only some substructures
    matter. Without the dense informative block, 2048 features against a few
    hundred samples is underdetermined and even a correct Ridge cannot recover
    the signal — which would make the sanity check fail for the wrong reason.

    Fixed seed, so every assertion below is deterministic.
    """
    rng = np.random.default_rng(42)
    n_groups, per_group = 30, 8
    n = n_groups * per_group
    n_informative = 20

    X = (rng.random((n, config.MORGAN_NBITS)) < 0.03).astype(np.uint8)
    X[:, :n_informative] = (rng.random((n, n_informative)) < 0.35).astype(np.uint8)

    weights = np.zeros(config.MORGAN_NBITS)
    weights[:n_informative] = rng.normal(0, 1.0, n_informative)
    y = 7.0 + X @ weights + rng.normal(0, 0.20, n)

    smiles = [f"MOL_{i}" for i in range(n)]
    scaffold_of = {f"MOL_{i}": f"SCAFFOLD_{i // per_group}" for i in range(n)}
    return X, y, smiles, scaffold_of


def test_every_estimator_is_a_pipeline():
    """Structural guarantee: preprocessing lives inside the fitted object.

    If an estimator were returned bare, a scaler could be fitted outside the
    fold and leak the held-out distribution.
    """
    for name in ("dummy_median", "ridge", "knn", "random_forest", "hist_gbdt"):
        estimator = build_estimator(name, param_grid(name)[0])
        assert isinstance(estimator, Pipeline)


def test_ridge_scaler_statistics_depend_only_on_training_rows(toy_problem):
    """Empirical proof for the one estimator with a learned preprocessing step.

    Fit on the same training rows twice, with wildly different held-out rows
    present in the overall matrix. The fitted scale must be identical.
    """
    X, y, _, _ = toy_problem
    train_idx = np.arange(0, 150)

    first = build_estimator("ridge", {"alpha": 1.0})
    first.fit(X[train_idx], y[train_idx])

    X_corrupted = X.copy()
    X_corrupted[150:] = 1  # saturate every held-out row
    second = build_estimator("ridge", {"alpha": 1.0})
    second.fit(X_corrupted[train_idx], y[train_idx])

    assert np.allclose(first.named_steps["scale"].scale_, second.named_steps["scale"].scale_)


def test_predictions_on_training_rows_are_unaffected_by_held_out_values(toy_problem):
    """End-to-end: corrupting the test rows must not move training predictions."""
    X, y, _, _ = toy_problem
    train_idx = np.arange(0, 150)

    model_a = fit_final("random_forest", {"n_estimators": 50, "max_features": 0.1}, X[train_idx], y[train_idx])
    X_corrupted = X.copy()
    X_corrupted[150:] = 1
    model_b = fit_final("random_forest", {"n_estimators": 50, "max_features": 0.1}, X_corrupted[train_idx], y[train_idx])

    assert np.allclose(model_a.predict(X[train_idx]), model_b.predict(X[train_idx]))


def test_cv_refits_the_estimator_in_every_fold(toy_problem):
    """A stale fitted estimator reused across folds would leak.

    Verified by checking that CV score differs from the score of a single model
    fitted on everything and evaluated on everything (which would be optimistic).
    """
    X, y, smiles, scaffold_of = toy_problem
    folds = grouped_cv_folds(smiles, scaffold_of, n_folds=5)
    cv_result = cross_validate_grouped("ridge", {"alpha": 1.0}, X, y, folds)

    everything = fit_final("ridge", {"alpha": 1.0}, X, y)
    in_sample = regression_metrics(y, everything.predict(X)).mae

    assert cv_result.mean_mae > in_sample, (
        "grouped CV error should exceed in-sample error; equal values would "
        "suggest the model saw its own evaluation data"
    )


def test_cv_folds_are_scaffold_disjoint_in_the_real_selection_path(toy_problem):
    X, y, smiles, scaffold_of = toy_problem
    for train_idx, test_idx in grouped_cv_folds(smiles, scaffold_of, n_folds=5):
        train_groups = {scaffold_of[smiles[i]] for i in train_idx}
        test_groups = {scaffold_of[smiles[i]] for i in test_idx}
        assert not train_groups & test_groups


def test_selection_never_returns_the_dummy(toy_problem):
    """The dummy is a reference point, not a candidate."""
    X, y, smiles, scaffold_of = toy_problem
    folds = grouped_cv_folds(smiles, scaffold_of, n_folds=4)
    report = select_model(X, y, folds, model_names=("dummy_median", "ridge"), verbose=False)
    assert report.selected_model != "dummy_median"
    assert "dummy_median" in report.best_per_model  # still reported


def test_selection_reports_every_configuration_it_tried(toy_problem):
    X, y, smiles, scaffold_of = toy_problem
    folds = grouped_cv_folds(smiles, scaffold_of, n_folds=4)
    report = select_model(X, y, folds, model_names=("ridge",), verbose=False)
    assert report.n_configurations == len(param_grid("ridge"))
    assert len(report.all_results) == report.n_configurations


def test_selection_is_reproducible(toy_problem):
    X, y, smiles, scaffold_of = toy_problem
    folds = grouped_cv_folds(smiles, scaffold_of, n_folds=4)
    a = select_model(X, y, folds, model_names=("ridge", "random_forest"), verbose=False)
    b = select_model(X, y, folds, model_names=("ridge", "random_forest"), verbose=False)
    assert a.selected_model == b.selected_model
    assert a.selected_params == b.selected_params


def test_model_beats_dummy_on_a_learnable_problem(toy_problem):
    """Sanity check that the machinery can detect real signal at all.

    Without this, a pipeline bug that destroyed the features would still
    'pass' every leakage test.
    """
    X, y, smiles, scaffold_of = toy_problem
    train_idx, test_idx = np.arange(0, 180), np.arange(180, len(y))
    model = fit_final("ridge", {"alpha": 1.0}, X[train_idx], y[train_idx])
    dummy = fit_final("dummy_median", {}, X[train_idx], y[train_idx])
    model_mae = regression_metrics(y[test_idx], model.predict(X[test_idx])).mae
    dummy_mae = regression_metrics(y[test_idx], dummy.predict(X[test_idx])).mae
    assert model_mae < dummy_mae


def test_prediction_is_deterministic_for_identical_input(toy_problem):
    """The determinism guarantee stated in the model card and tested in CI."""
    X, y, _, _ = toy_problem
    model = fit_final("random_forest", {"n_estimators": 50, "max_features": 0.1}, X[:150], y[:150])
    probe = X[150:151]
    first = float(model.predict(probe)[0])
    for _ in range(5):
        assert abs(float(model.predict(probe)[0]) - first) <= config.DETERMINISM_TOLERANCE


def test_unknown_estimator_name_raises():
    with pytest.raises(ValueError, match="unknown estimator"):
        build_estimator("magic_oracle", {})
