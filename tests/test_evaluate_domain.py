"""Tests for metrics, applicability domain and conformal calibration."""

from __future__ import annotations

import math

import numpy as np
import pytest

from moleculelab import config
from moleculelab.applicability import (
    TrainingReference,
    assess_domain,
    calibrate_conformal,
    evaluate_conformal_coverage,
    novelty_bin_label,
)
from moleculelab.evaluate import (
    bootstrap_group_intervals,
    compare_to_baseline,
    errors_by_novelty_bin,
    regression_metrics,
    residual_summary,
)


# ==========================================================================
# Metrics
# ==========================================================================


def test_perfect_prediction():
    y = [5.0, 6.0, 7.0, 8.0, 9.0]
    metrics = regression_metrics(y, y)
    assert metrics.mae == pytest.approx(0.0)
    assert metrics.rmse == pytest.approx(0.0)
    assert metrics.r2 == pytest.approx(1.0)
    assert metrics.spearman == pytest.approx(1.0)
    assert metrics.bias == pytest.approx(0.0)


def test_known_mae_and_rmse():
    """Hand-computed: errors of +1 and -1 give MAE 1, RMSE 1."""
    metrics = regression_metrics([5.0, 7.0], [6.0, 6.0])
    assert metrics.mae == pytest.approx(1.0)
    assert metrics.rmse == pytest.approx(1.0)
    assert metrics.bias == pytest.approx(0.0)


def test_rmse_exceeds_mae_when_errors_are_uneven():
    """RMSE penalises the single large error more than MAE does."""
    metrics = regression_metrics([5.0, 5.0, 5.0, 5.0], [5.0, 5.0, 5.0, 9.0])
    assert metrics.mae == pytest.approx(1.0)
    assert metrics.rmse == pytest.approx(2.0)
    assert metrics.rmse > metrics.mae


def test_bias_sign_means_over_prediction():
    """Positive bias = the model predicts more potent than measured."""
    metrics = regression_metrics([6.0, 6.0], [7.0, 7.0])
    assert metrics.bias == pytest.approx(1.0)


def test_r2_of_mean_predictor_is_zero():
    y = [4.0, 6.0, 8.0, 10.0]
    mean_pred = [np.mean(y)] * len(y)
    assert regression_metrics(y, mean_pred).r2 == pytest.approx(0.0, abs=1e-9)


def test_r2_can_be_negative():
    """A model worse than predicting the mean has negative R2."""
    assert regression_metrics([5.0, 6.0, 7.0], [9.0, 2.0, 9.0]).r2 < 0


def test_spearman_is_rank_based_not_value_based():
    """A monotone but non-linear transform keeps Spearman at 1."""
    y_true = [1.0, 2.0, 3.0, 4.0, 5.0]
    y_pred = [1.0, 4.0, 9.0, 16.0, 25.0]
    metrics = regression_metrics(y_true, y_pred)
    assert metrics.spearman == pytest.approx(1.0)
    assert metrics.pearson < 1.0


def test_constant_prediction_gives_nan_correlation_not_a_crash():
    """The median dummy produces a constant; correlation is undefined."""
    metrics = regression_metrics([5.0, 6.0, 7.0, 8.0], [6.5] * 4)
    assert math.isnan(metrics.spearman)
    assert math.isfinite(metrics.mae)


def test_metrics_reject_shape_mismatch():
    with pytest.raises(ValueError, match="shape mismatch"):
        regression_metrics([1.0, 2.0], [1.0])


def test_metrics_reject_empty_sample():
    with pytest.raises(ValueError, match="empty"):
        regression_metrics([], [])


def test_compare_to_baseline_detects_no_improvement():
    model = regression_metrics([5.0, 6.0, 7.0], [9.0, 2.0, 9.0])
    baseline = regression_metrics([5.0, 6.0, 7.0], [6.0, 6.0, 6.0])
    comparison = compare_to_baseline(model, baseline)
    assert comparison["beats_baseline"] is False
    assert "NO IMPROVEMENT" in comparison["interpretation"]


def test_compare_to_baseline_reports_improvement():
    model = regression_metrics([5.0, 6.0, 7.0], [5.1, 6.1, 6.9])
    baseline = regression_metrics([5.0, 6.0, 7.0], [6.0, 6.0, 6.0])
    comparison = compare_to_baseline(model, baseline)
    assert comparison["beats_baseline"] is True
    assert comparison["mae_reduction_log_units"] > 0


# ==========================================================================
# Novelty binning and error tables
# ==========================================================================


@pytest.mark.parametrize(
    "similarity, expected",
    [
        (0.0, "very novel"),
        (0.39, "very novel"),
        (0.40, "novel"),
        (0.54, "novel"),
        (0.55, "related"),
        (0.69, "related"),
        (0.70, "close analogue"),
        (0.84, "close analogue"),
        (0.85, "near-duplicate"),
        (1.0, "near-duplicate"),
    ],
)
def test_novelty_bin_boundaries(similarity, expected):
    """Bin edges are pre-specified; this pins them so they cannot drift."""
    assert novelty_bin_label(similarity) == expected


def test_errors_by_novelty_covers_all_bins():
    rng = np.random.default_rng(0)
    n = 300
    sims = rng.uniform(0, 1, n)
    y_true = rng.uniform(4, 10, n)
    y_pred = y_true + rng.normal(0, 0.5, n)
    table = errors_by_novelty_bin(y_true, y_pred, sims)
    assert len(table) == len(config.NOVELTY_BINS)
    assert sum(row["n"] for row in table) == n


def test_errors_by_novelty_flags_sparse_bins():
    table = errors_by_novelty_bin([7.0], [7.1], [0.95])
    sparse = [row for row in table if row["n"] < 2]
    assert all("note" in row for row in sparse)


def test_residual_summary_fractions():
    """Residuals 0.0 .. 2.0; five are <= 0.5 log and seven are <= 1.0 log."""
    y_true = [7.0] * 10
    y_pred = [7.0, 7.1, 7.2, 7.3, 7.4, 7.6, 7.8, 8.2, 8.6, 9.0]
    summary = residual_summary(y_true, y_pred)
    assert summary["fraction_within_0.5_log"] == pytest.approx(0.5)
    assert summary["fraction_within_1.0_log"] == pytest.approx(0.7)
    assert len(summary["histogram"]["counts"]) == 24
    assert sum(summary["histogram"]["counts"]) == 10


# ==========================================================================
# Group bootstrap
# ==========================================================================


def test_bootstrap_refuses_too_few_groups():
    result = bootstrap_group_intervals([7.0, 8.0], [7.1, 8.1], ["S1", "S1"])
    assert result["available"] is False
    assert "only 1" in result["reason"]


def test_bootstrap_produces_an_interval_containing_the_point_estimate():
    rng = np.random.default_rng(1)
    n = 200
    groups = [f"S{i % 20}" for i in range(n)]
    y_true = rng.uniform(5, 9, n)
    y_pred = y_true + rng.normal(0, 0.4, n)
    point = regression_metrics(y_true, y_pred)
    result = bootstrap_group_intervals(y_true, y_pred, groups, n_resamples=400)
    assert result["available"] is True
    assert result["mae"]["low"] <= point.mae <= result["mae"]["high"]


def test_bootstrap_is_reproducible():
    rng = np.random.default_rng(2)
    n = 150
    groups = [f"S{i % 15}" for i in range(n)]
    y_true = rng.uniform(5, 9, n)
    y_pred = y_true + rng.normal(0, 0.4, n)
    a = bootstrap_group_intervals(y_true, y_pred, groups, n_resamples=200, seed=5)
    b = bootstrap_group_intervals(y_true, y_pred, groups, n_resamples=200, seed=5)
    assert a["mae"] == b["mae"]


# ==========================================================================
# Applicability domain
# ==========================================================================


@pytest.fixture
def reference():
    return TrainingReference(
        smiles=[
            "CC(=O)Oc1ccccc1C(=O)O",
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
            "c1ccc(Nc2ncnc3ccccc23)cc1",
            "CCCCCCCCCC",
        ],
        molecule_ids=["CHEMBL25", "CHEMBL939", "CHEMBL_Q", "CHEMBL_ALK"],
        pic50=[5.0, 8.5, 7.5, 4.0],
        n_measurements=[3, 5, 1, 1],
    )


def test_identical_molecule_has_similarity_one(reference):
    assessment = assess_domain("CC(=O)Oc1ccccc1C(=O)O", reference)
    assert assessment.max_tanimoto == pytest.approx(1.0)
    assert assessment.is_near_duplicate is True
    assert assessment.novelty_bin == "near-duplicate"


def test_exact_training_hit_is_labelled_as_such(reference):
    """A training compound must be flagged, not sold as prospective validation."""
    assessment = assess_domain("CC(=O)Oc1ccccc1C(=O)O", reference)
    assert any("lookup of known chemistry" in w for w in assessment.warnings)


def test_dissimilar_molecule_is_flagged_out_of_domain(reference):
    assessment = assess_domain("O=S(=O)(N)c1ccc(Cl)cc1", reference)
    assert assessment.max_tanimoto < config.OUT_OF_DOMAIN_THRESHOLD
    assert assessment.in_domain is False
    assert any("OUT OF DOMAIN" in w for w in assessment.warnings)


def test_nearest_analogs_are_real_training_compounds_sorted_by_similarity(reference):
    assessment = assess_domain(
        "COc1cc2ncnc(Nc3ccc(F)cc3)c2cc1OCCCN1CCOCC1", reference, n_analogs=3
    )
    sims = [a.tanimoto for a in assessment.nearest_analogs]
    assert sims == sorted(sims, reverse=True)
    assert len(assessment.nearest_analogs) == 3
    for analog in assessment.nearest_analogs:
        assert analog.standardized_smiles in reference.smiles
        assert analog.chembl_url.startswith("https://www.ebi.ac.uk/chembl/")


def test_nearest_analog_ic50_matches_its_pic50(reference):
    assessment = assess_domain("c1ccc(Nc2ncnc3ccccc23)cc1", reference, n_analogs=1)
    analog = assessment.nearest_analogs[0]
    assert analog.measured_ic50_nm == pytest.approx(
        10 ** (9 - analog.measured_pic50), rel=1e-3
    )


def test_domain_assessment_reports_historical_error_for_the_band(reference):
    """The honest form of 'confidence': measured past error, not a probability."""
    table = [
        {"label": "near-duplicate", "mae": 0.41, "n": 86},
        {"label": "very novel", "mae": 1.05, "n": 40},
    ]
    assessment = assess_domain(
        "CC(=O)Oc1ccccc1C(=O)O", reference, bin_error_table=table
    )
    assert assessment.historical_mae_in_bin == pytest.approx(0.41)
    assert assessment.bin_sample_size == 86


def test_empty_reference_is_handled():
    empty = TrainingReference(smiles=[], molecule_ids=[], pic50=[])
    assessment = assess_domain("CCO", empty)
    assert assessment.in_domain is False
    assert assessment.nearest_analogs == []


def test_training_reference_rejects_mismatched_lengths():
    with pytest.raises(ValueError):
        TrainingReference(smiles=["CCO"], molecule_ids=[], pic50=[7.0])


# ==========================================================================
# Conformal prediction
# ==========================================================================


def test_conformal_requires_enough_calibration_data():
    with pytest.raises(ValueError, match="calibration"):
        calibrate_conformal([7.0] * 5, [7.1] * 5)


def test_conformal_half_width_reflects_residual_spread():
    rng = np.random.default_rng(3)
    y_true = rng.uniform(5, 9, 500)
    tight = calibrate_conformal(y_true, y_true + rng.normal(0, 0.2, 500))
    wide = calibrate_conformal(y_true, y_true + rng.normal(0, 1.0, 500))
    assert wide.half_width > tight.half_width


def test_conformal_achieves_nominal_coverage_when_exchangeable():
    """Under exchangeability the guarantee holds — the positive control."""
    rng = np.random.default_rng(4)
    y_cal = rng.uniform(5, 9, 1000)
    pred_cal = y_cal + rng.normal(0, 0.6, 1000)
    calibration = calibrate_conformal(y_cal, pred_cal, alpha=0.1)

    y_test = rng.uniform(5, 9, 1000)
    pred_test = y_test + rng.normal(0, 0.6, 1000)
    covered = np.abs(pred_test - y_test) <= calibration.half_width
    assert covered.mean() == pytest.approx(0.90, abs=0.04)


def test_conformal_coverage_report_is_broken_out_by_novelty_band():
    rng = np.random.default_rng(5)
    y_cal = rng.uniform(5, 9, 400)
    calibration = calibrate_conformal(y_cal, y_cal + rng.normal(0, 0.5, 400))

    n = 400
    sims = rng.uniform(0, 1, n)
    y_test = rng.uniform(5, 9, n)
    # Error deliberately grows as similarity falls — the real-world pattern.
    noise_scale = 1.5 - sims
    y_pred = y_test + rng.normal(0, 1, n) * noise_scale
    calibration = evaluate_conformal_coverage(calibration, y_test, y_pred, sims)

    assert calibration.empirical_coverage_overall is not None
    assert len(calibration.coverage_by_bin) == len(config.NOVELTY_BINS)
    with_coverage = [r for r in calibration.coverage_by_bin if "empirical_coverage" in r]
    assert with_coverage
    # Coverage must be worse for the most novel band than the most similar one.
    assert with_coverage[0]["empirical_coverage"] < with_coverage[-1]["empirical_coverage"]


def test_conformal_states_its_assumption():
    """An interval without its assumption is a misleading interval."""
    rng = np.random.default_rng(6)
    y = rng.uniform(5, 9, 100)
    calibration = calibrate_conformal(y, y + rng.normal(0, 0.5, 100))
    assert "exchangeab" in calibration.assumption.lower()
    assert "scaffold shift" in calibration.assumption.lower()


def test_conformal_interval_is_symmetric_around_the_prediction():
    rng = np.random.default_rng(7)
    y = rng.uniform(5, 9, 100)
    calibration = calibrate_conformal(y, y + rng.normal(0, 0.5, 100))
    low, high = calibration.interval(7.0)
    assert low == pytest.approx(7.0 - calibration.half_width)
    assert high == pytest.approx(7.0 + calibration.half_width)


# ==========================================================================
# JSON serialisation — strict output for the browser
# ==========================================================================


def test_metrics_with_undefined_correlation_serialise_as_null():
    """NaN is meaningful here but is not valid JSON.

    The median dummy predicts a constant, so Spearman is genuinely undefined.
    Python's json module writes a bare `NaN` token, which Python can read back
    but the browser's JSON.parse rejects outright — a bundle that only fails
    once it reaches a browser. Every artifact is therefore written through
    dump_strict_json, which maps non-finite values to null.
    """
    import json

    from moleculelab.provenance import dump_strict_json, json_safe

    metrics = regression_metrics([5.0, 6.0, 7.0, 8.0], [6.5] * 4)
    assert math.isnan(metrics.spearman)  # the value itself is still NaN

    text = dump_strict_json(metrics.to_dict())
    assert "NaN" not in text
    assert "Infinity" not in text

    parsed = json.loads(text)  # strict by default; would raise on a bare NaN
    assert parsed["spearman"] is None
    assert parsed["mae"] == pytest.approx(metrics.mae)
    assert parsed["n"] == 4

    assert json_safe(float("inf")) is None
    assert json_safe(float("-inf")) is None
    assert json_safe({"a": [float("nan"), 1.0]}) == {"a": [None, 1.0]}


def test_strict_json_rejects_unsanitised_non_finite_values():
    """allow_nan=False means a missed NaN is a loud error, not a bad file."""
    import json

    with pytest.raises(ValueError):
        json.dumps({"x": float("nan")}, allow_nan=False)
