"""Applicability domain: how far is this molecule from what the model saw?

The guiding principle (DECISIONS.md D9): report *measured historical error* for
molecules at a given distance from the training set. Never dress similarity up
as a probability, and never present an interval without its assumption.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Any, Sequence

import numpy as np

from . import config
from .features import bulk_tanimoto, morgan_fingerprint, mol_from_smiles


@dataclass
class NearestAnalog:
    """A real training compound, with its real measured value and source."""

    standardized_smiles: str
    molecule_chembl_id: str
    tanimoto: float
    measured_pic50: float
    measured_ic50_nm: float
    n_measurements: int
    chembl_url: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class DomainAssessment:
    max_tanimoto: float
    novelty_bin: str
    in_domain: bool
    is_near_duplicate: bool
    nearest_analogs: list[NearestAnalog]
    warnings: list[str]
    historical_mae_in_bin: float | None = None
    bin_sample_size: int | None = None

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["nearest_analogs"] = [a.to_dict() for a in self.nearest_analogs]
        return payload


class TrainingReference:
    """Precomputed fingerprints and labels for the training set.

    Held in memory by the API so each prediction costs one bulk Tanimoto pass
    (a C++ popcount loop) rather than re-featurising the training set.
    """

    def __init__(
        self,
        smiles: Sequence[str],
        molecule_ids: Sequence[str],
        pic50: Sequence[float],
        n_measurements: Sequence[int] | None = None,
    ) -> None:
        if not (len(smiles) == len(molecule_ids) == len(pic50)):
            raise ValueError("smiles, molecule_ids and pic50 must be the same length")
        self.smiles = list(smiles)
        self.molecule_ids = list(molecule_ids)
        self.pic50 = np.asarray(pic50, dtype=np.float64)
        self.n_measurements = list(n_measurements or [1] * len(smiles))
        self.fingerprints = [morgan_fingerprint(mol_from_smiles(s)) for s in self.smiles]

    def __len__(self) -> int:
        return len(self.smiles)

    def similarities(self, query_smiles: str) -> np.ndarray:
        query_fp = morgan_fingerprint(mol_from_smiles(query_smiles))
        return bulk_tanimoto(query_fp, self.fingerprints)


def novelty_bin_label(similarity: float, bins: list[tuple[float, float, str]] | None = None) -> str:
    """Map a max-similarity value to its pre-specified band label."""
    for low, high, label in bins or config.NOVELTY_BINS:
        if low <= similarity < high:
            return label
    return (bins or config.NOVELTY_BINS)[-1][2]


def assess_domain(
    query_smiles: str,
    reference: TrainingReference,
    n_analogs: int = config.N_NEAREST_ANALOGS,
    bin_error_table: list[dict[str, Any]] | None = None,
) -> DomainAssessment:
    """Locate a query molecule relative to the training set.

    `bin_error_table` is the measured held-out error per novelty band produced
    by `evaluate.errors_by_novelty_bin`. Passing it lets the assessment answer
    the only question that matters — "how wrong has this model actually been on
    molecules this novel?" — with a historical number rather than a guess.
    """
    sims = reference.similarities(query_smiles)
    if sims.size == 0:
        return DomainAssessment(
            max_tanimoto=0.0,
            novelty_bin="unknown",
            in_domain=False,
            is_near_duplicate=False,
            nearest_analogs=[],
            warnings=["the training reference set is empty; no domain assessment is possible"],
        )

    max_sim = float(sims.max())
    label = novelty_bin_label(max_sim)
    order = np.argsort(-sims)[:n_analogs]

    analogs = [
        NearestAnalog(
            standardized_smiles=reference.smiles[i],
            molecule_chembl_id=reference.molecule_ids[i],
            tanimoto=round(float(sims[i]), 4),
            measured_pic50=round(float(reference.pic50[i]), 4),
            measured_ic50_nm=round(10.0 ** (9.0 - float(reference.pic50[i])), 3),
            n_measurements=reference.n_measurements[i],
            chembl_url=f"https://www.ebi.ac.uk/chembl/compound_report_card/{reference.molecule_ids[i]}/",
        )
        for i in order
    ]

    warnings: list[str] = []
    is_near_duplicate = max_sim >= config.NEAR_DUPLICATE_THRESHOLD
    in_domain = max_sim >= config.OUT_OF_DOMAIN_THRESHOLD

    if not in_domain:
        warnings.append(
            f"OUT OF DOMAIN: nearest training compound is only {max_sim:.2f} Tanimoto similar "
            f"(threshold {config.OUT_OF_DOMAIN_THRESHOLD}). This prediction is an extrapolation "
            "and should not be relied on."
        )
    if is_near_duplicate:
        warnings.append(
            f"This molecule is {max_sim:.2f} Tanimoto similar to a training compound. "
            "The prediction is close to a lookup of known chemistry, not a test of the model."
        )

    historical_mae: float | None = None
    bin_n: int | None = None
    if bin_error_table:
        for entry in bin_error_table:
            if entry.get("label") == label:
                historical_mae = entry.get("mae")
                bin_n = entry.get("n")
                break
        if historical_mae is not None:
            warnings.append(
                f"On held-out compounds in the '{label}' band (n={bin_n}), this model's "
                f"measured mean absolute error was {historical_mae:.2f} log units."
            )

    return DomainAssessment(
        max_tanimoto=round(max_sim, 4),
        novelty_bin=label,
        in_domain=in_domain,
        is_near_duplicate=is_near_duplicate,
        nearest_analogs=analogs,
        warnings=warnings,
        historical_mae_in_bin=historical_mae,
        bin_sample_size=bin_n,
    )


# --------------------------------------------------------------------------
# Split conformal prediction intervals
# --------------------------------------------------------------------------


@dataclass
class ConformalCalibration:
    """Split-conformal interval width, calibrated on the validation split.

    Method: take absolute residuals on a split the model never trained on,
    and use their (1-alpha) quantile as a fixed half-width. The guarantee is
    marginal coverage of 1-alpha **under exchangeability** between the
    calibration data and future queries.

    That assumption is exactly what a scaffold split breaks. A molecule from an
    unseen scaffold class is not exchangeable with the validation compounds, so
    the nominal 90% is not delivered there. Rather than hide this, we store
    per-novelty-band empirical coverage so the UI can show where the guarantee
    holds and where it fails.
    """

    alpha: float
    half_width: float
    n_calibration: int
    nominal_coverage: float
    empirical_coverage_overall: float | None = None
    coverage_by_bin: list[dict[str, Any]] = None  # type: ignore[assignment]
    assumption: str = (
        "Marginal coverage holds only if calibration and query molecules are "
        "exchangeable. Scaffold shift violates this, so coverage degrades for "
        "novel chemistry — see coverage_by_bin."
    )

    def __post_init__(self) -> None:
        if self.coverage_by_bin is None:
            self.coverage_by_bin = []

    def interval(self, prediction: float) -> tuple[float, float]:
        return (prediction - self.half_width, prediction + self.half_width)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def calibrate_conformal(
    y_true_calibration: Sequence[float],
    y_pred_calibration: Sequence[float],
    alpha: float = config.CONFORMAL_ALPHA,
) -> ConformalCalibration:
    """Fit the conformal half-width on held-out calibration residuals."""
    residuals = np.abs(
        np.asarray(y_pred_calibration, dtype=np.float64)
        - np.asarray(y_true_calibration, dtype=np.float64)
    )
    n = int(residuals.size)
    if n < 20:
        raise ValueError(
            f"only {n} calibration points; split conformal needs enough data for "
            "the quantile to be stable (require >= 20)"
        )
    # Finite-sample corrected quantile level: ceil((n+1)(1-alpha))/n
    level = min(1.0, np.ceil((n + 1) * (1 - alpha)) / n)
    half_width = float(np.quantile(residuals, level, method="higher"))
    return ConformalCalibration(
        alpha=alpha,
        half_width=round(half_width, 4),
        n_calibration=n,
        nominal_coverage=round(1 - alpha, 3),
    )


def evaluate_conformal_coverage(
    calibration: ConformalCalibration,
    y_true: Sequence[float],
    y_pred: Sequence[float],
    max_similarity: Sequence[float],
    bins: list[tuple[float, float, str]] | None = None,
) -> ConformalCalibration:
    """Measure actual coverage on the test split, overall and per novelty band.

    Reporting only the overall number would be misleading: it averages a band
    where coverage is fine with one where the interval is far too narrow.
    """
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    sims = np.asarray(max_similarity, dtype=np.float64)
    covered = np.abs(y_pred - y_true) <= calibration.half_width

    calibration.empirical_coverage_overall = round(float(covered.mean()), 4)
    rows: list[dict[str, Any]] = []
    for low, high, label in bins or config.NOVELTY_BINS:
        mask = (sims >= low) & (sims < high)
        n = int(mask.sum())
        row: dict[str, Any] = {"label": label, "bin_low": low, "bin_high": min(high, 1.0), "n": n}
        if n >= 5:
            row["empirical_coverage"] = round(float(covered[mask].mean()), 4)
            row["mean_interval_width"] = round(2 * calibration.half_width, 4)
            row["meets_nominal"] = bool(
                covered[mask].mean() >= calibration.nominal_coverage - 0.05
            )
        else:
            row["note"] = "too few compounds to estimate coverage"
        rows.append(row)
    calibration.coverage_by_bin = rows
    return calibration
