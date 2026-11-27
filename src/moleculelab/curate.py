"""Curation: raw ChEMBL records -> one defensible label per structure.

The whole module is written as small pure functions so each decision in
DECISIONS.md has a directly testable counterpart.

Pipeline shape:
    activities + assays
      -> assay eligibility join       (D2)
      -> record-level validity        (D2, D3)
      -> pIC50 conversion             (D4)
      -> structure standardization    (D5)
      -> replicate aggregation        (D6)
      -> curated dataset
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Iterable

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

from . import config

# RDKit logs every sanitization complaint to stderr. We capture failures
# explicitly in the exclusion funnel instead, so silence the global logger.
RDLogger.DisableLog("rdApp.*")


# ==========================================================================
# Exclusion accounting
# ==========================================================================


@dataclass
class ExclusionFunnel:
    """An honest, ordered account of what was dropped and why.

    This is a first-class scientific artifact, not debug output: a reviewer
    judges a curated dataset largely by what its author chose to remove.
    """

    steps: list[dict[str, Any]] = field(default_factory=list)

    def add(self, label: str, kept: int, dropped: int, reason: str, detail: dict[str, int] | None = None) -> None:
        self.steps.append(
            {
                "step": len(self.steps) + 1,
                "label": label,
                "kept": kept,
                "dropped": dropped,
                "reason": reason,
                "detail": detail or {},
            }
        )

    def to_list(self) -> list[dict[str, Any]]:
        return list(self.steps)


# ==========================================================================
# D4 — pIC50 conversion
# ==========================================================================


def ic50_nm_to_pic50(ic50_nm: float) -> float:
    """Convert IC50 in nanomolar to pIC50.

        pIC50 = -log10(IC50 in M) = 9 - log10(IC50 in nM)

    Higher pIC50 means lower IC50, i.e. more potent.

    >>> ic50_nm_to_pic50(1.0)
    9.0
    >>> ic50_nm_to_pic50(1000.0)
    6.0

    Raises ValueError for non-positive input: an IC50 of zero or less is
    physically impossible and must never be coerced into a label.
    """
    if ic50_nm is None or not math.isfinite(ic50_nm) or ic50_nm <= 0:
        raise ValueError(f"IC50 must be a finite positive value in nM, got {ic50_nm!r}")
    return 9.0 - math.log10(ic50_nm)


def pic50_to_ic50_nm(pic50: float) -> float:
    """Inverse of :func:`ic50_nm_to_pic50`, for indicative display only."""
    if pic50 is None or not math.isfinite(pic50):
        raise ValueError(f"pIC50 must be finite, got {pic50!r}")
    return 10.0 ** (9.0 - pic50)


def is_censored(standard_relation: str | None) -> bool:
    """True when the measurement is only bounded (D3).

    A censored value carries real information, but not the information a plain
    regression needs, so it is excluded rather than coerced to its bound.
    """
    return standard_relation is not None and standard_relation.strip() != "="


# ==========================================================================
# D5 — structure standardization
# ==========================================================================


@dataclass
class StandardizedMolecule:
    smiles: str
    inchikey: str
    mol: Any = field(repr=False, default=None)
    had_multiple_fragments: bool = False
    was_charged: bool = False
    has_stereocentres: bool = False


class StandardizationError(ValueError):
    """Structure could not be standardized; the record is excluded."""


_LARGEST_FRAGMENT_CHOOSER = rdMolStandardize.LargestFragmentChooser()
_UNCHARGER = rdMolStandardize.Uncharger()


def standardize_smiles(smiles: str) -> StandardizedMolecule:
    """Turn a registered SMILES into one canonical parent structure.

    Steps, each a documented choice (DECISIONS.md D5):

    1. parse + sanitize        — reject anything RDKit cannot read
    2. Cleanup                 — normalise functional groups, remove Hs, disconnect metals
    3. LargestFragmentChooser  — drop counter-ions; the salt is not the pharmacophore
    4. Uncharger               — neutralise registration artefacts
    5. element whitelist       — refuse chemistry the model has no basis for
    6. canonical SMILES WITH stereochemistry — enantiomers are different molecules

    Deliberately NOT done: stereochemistry stripping, tautomer canonicalization.
    """
    if not smiles or not isinstance(smiles, str):
        raise StandardizationError("empty or non-string SMILES")
    if len(smiles) > config.MAX_SMILES_LENGTH:
        raise StandardizationError(
            f"SMILES longer than {config.MAX_SMILES_LENGTH} characters"
        )

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise StandardizationError("RDKit could not parse the SMILES")

    had_multiple_fragments = len(Chem.GetMolFrags(mol)) > 1

    try:
        mol = rdMolStandardize.Cleanup(mol)
    except Exception as exc:  # RDKit raises bare exceptions here
        raise StandardizationError(f"Cleanup failed: {exc}") from exc
    if mol is None or mol.GetNumAtoms() == 0:
        raise StandardizationError("structure empty after cleanup")

    if len(Chem.GetMolFrags(mol)) > 1:
        mol = _LARGEST_FRAGMENT_CHOOSER.choose(mol)
        if mol is None or mol.GetNumAtoms() == 0:
            raise StandardizationError("no usable fragment after salt removal")

    was_charged = any(atom.GetFormalCharge() != 0 for atom in mol.GetAtoms())
    try:
        mol = _UNCHARGER.uncharge(mol)
    except Exception as exc:
        raise StandardizationError(f"uncharging failed: {exc}") from exc

    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        raise StandardizationError(f"sanitization failed after standardization: {exc}") from exc

    elements = {atom.GetSymbol() for atom in mol.GetAtoms()}
    disallowed = elements - config.ALLOWED_ELEMENTS
    if disallowed:
        raise StandardizationError(
            f"contains unsupported element(s): {', '.join(sorted(disallowed))}"
        )

    if mol.GetNumHeavyAtoms() > config.MAX_HEAVY_ATOMS:
        raise StandardizationError(
            f"{mol.GetNumHeavyAtoms()} heavy atoms exceeds limit {config.MAX_HEAVY_ATOMS}"
        )
    if mol.GetNumHeavyAtoms() < 2:
        raise StandardizationError("fewer than 2 heavy atoms after standardization")

    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    canonical = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    if not canonical:
        raise StandardizationError("canonical SMILES generation returned empty")

    return StandardizedMolecule(
        smiles=canonical,
        inchikey=Chem.MolToInchiKey(mol) or "",
        mol=mol,
        had_multiple_fragments=had_multiple_fragments,
        was_charged=was_charged,
        has_stereocentres=bool(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)),
    )


def compute_descriptors(mol: Any) -> dict[str, float]:
    """Interpretable physicochemical descriptors, units in DESCRIPTOR_SPEC."""
    return {
        "mol_weight": round(float(Descriptors.MolWt(mol)), 3),
        "logp_crippen": round(float(Descriptors.MolLogP(mol)), 3),
        "tpsa": round(float(Descriptors.TPSA(mol)), 3),
        "num_h_donors": int(rdMolDescriptors.CalcNumHBD(mol)),
        "num_h_acceptors": int(rdMolDescriptors.CalcNumHBA(mol)),
        "num_rotatable_bonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "num_aromatic_rings": int(rdMolDescriptors.CalcNumAromaticRings(mol)),
        "fraction_csp3": round(float(rdMolDescriptors.CalcFractionCSP3(mol)), 4),
        "heavy_atom_count": int(mol.GetNumHeavyAtoms()),
    }


# ==========================================================================
# Stage 1 — assay eligibility join (D2)
# ==========================================================================


def build_assay_eligibility(
    assays: Iterable[dict[str, Any]],
) -> tuple[set[str], dict[str, str], dict[str, int]]:
    """Partition assays into eligible / rejected with counted reasons.

    Returns (eligible_ids, reason_by_assay_id, reason_counts).
    """
    from .chembl import assay_is_eligible

    eligible: set[str] = set()
    reasons: dict[str, str] = {}
    counts: dict[str, int] = {}

    for assay in assays:
        assay_id = assay.get("assay_chembl_id")
        if not assay_id:
            continue
        ok, reason = assay_is_eligible(assay)
        reasons[assay_id] = reason
        if ok:
            eligible.add(assay_id)
        else:
            # Collapse the parametrised reason to a stable category for counting.
            category = reason.split(" (")[0].split("=")[0].strip()
            if "bao_format" in reason:
                category = "non-biochemical assay format"
            elif "confidence_score" in reason:
                category = "not a direct target assignment"
            elif "relationship_type" in reason:
                category = "indirect target relationship"
            elif "variant sequence" in reason:
                category = "mutant protein variant"
            elif "assay_type" in reason:
                category = "not a binding assay"
            counts[category] = counts.get(category, 0) + 1

    return eligible, reasons, counts


# ==========================================================================
# Stage 2 — record-level curation
# ==========================================================================


@dataclass
class CuratedRecord:
    """One surviving activity measurement, fully traceable to its source."""

    activity_id: int
    molecule_chembl_id: str
    parent_molecule_chembl_id: str
    assay_chembl_id: str
    document_chembl_id: str | None
    document_year: int | None
    original_smiles: str
    standardized_smiles: str
    inchikey: str
    ic50_nm: float
    pic50: float
    chembl_pchembl_value: float | None
    assay_description: str | None
    had_multiple_fragments: bool
    was_charged: bool
    has_stereocentres: bool


def curate_records(
    activities: Iterable[dict[str, Any]],
    eligible_assay_ids: set[str],
    assay_reasons: dict[str, str],
    funnel: ExclusionFunnel,
) -> tuple[list[CuratedRecord], dict[str, Any]]:
    """Apply record-level rules and return surviving measurements.

    Order matters for an interpretable funnel: cheap metadata rules first,
    expensive chemistry last, so each count answers one question.
    """
    activities = list(activities)
    total_in = len(activities)
    funnel.add(
        "ChEMBL activity snapshot",
        kept=total_in,
        dropped=0,
        reason="records returned by the server-side activity filters",
    )

    # --- assay eligibility (the join the API cannot do) -------------------
    after_assay: list[dict[str, Any]] = []
    assay_reject_counts: dict[str, int] = {}
    for record in activities:
        assay_id = record.get("assay_chembl_id")
        if assay_id in eligible_assay_ids:
            after_assay.append(record)
        else:
            reason = assay_reasons.get(assay_id, "assay not present in snapshot")
            if "bao_format" in reason:
                key = "cell-based or unspecified assay format"
            elif "confidence_score" in reason:
                key = "homologous (not direct) target assignment"
            elif "relationship_type" in reason:
                key = "indirect target relationship"
            elif "variant" in reason:
                key = "mutant protein variant"
            else:
                key = "assay missing from snapshot"
            assay_reject_counts[key] = assay_reject_counts.get(key, 0) + 1
    funnel.add(
        "Eligible assay join",
        kept=len(after_assay),
        dropped=total_in - len(after_assay),
        reason=(
            "assay must be confidence_score=9 (direct), relationship D, "
            "assay_type B and bao_format BAO_0000357 (single protein / biochemical)"
        ),
        detail=assay_reject_counts,
    )

    # --- explicit mutant annotation on the activity record ---------------
    after_variant = [
        r for r in after_assay
        if not r.get("assay_variant_mutation") and not r.get("assay_variant_accession")
    ]
    funnel.add(
        "Wild-type only",
        kept=len(after_variant),
        dropped=len(after_assay) - len(after_variant),
        reason="activity records annotated with a mutation (e.g. T790M, L858R) are a different biological endpoint",
    )

    # --- censored relations (defence in depth; also filtered server-side) --
    after_censored = [r for r in after_variant if not is_censored(r.get("standard_relation"))]
    funnel.add(
        "Exact measurements only",
        kept=len(after_censored),
        dropped=len(after_variant) - len(after_censored),
        reason="censored values (>, <, >=) bound the result but do not measure it; coercing them biases labels",
    )

    # --- usable numeric value --------------------------------------------
    after_value: list[dict[str, Any]] = []
    bad_value = 0
    for record in after_censored:
        try:
            value = float(record.get("standard_value"))
            if not math.isfinite(value) or value <= 0:
                raise ValueError
            if record.get("standard_units") != "nM":
                raise ValueError
            after_value.append(record)
        except (TypeError, ValueError):
            bad_value += 1
    funnel.add(
        "Valid positive nM value",
        kept=len(after_value),
        dropped=bad_value,
        reason="value must be a finite positive number reported in nM",
    )

    # --- pIC50 range ------------------------------------------------------
    curated: list[CuratedRecord] = []
    out_of_range = 0
    parse_failures: dict[str, int] = {}
    standardization_failures = 0
    max_pchembl_delta = 0.0
    pchembl_compared = 0

    for record in after_value:
        ic50 = float(record["standard_value"])
        pic50 = ic50_nm_to_pic50(ic50)
        if not (config.PIC50_MIN <= pic50 <= config.PIC50_MAX):
            out_of_range += 1
            continue

        # Self-check against ChEMBL's own derived value (D4).
        chembl_p = record.get("pchembl_value")
        chembl_p_float: float | None = None
        if chembl_p is not None:
            try:
                chembl_p_float = float(chembl_p)
                max_pchembl_delta = max(max_pchembl_delta, abs(chembl_p_float - pic50))
                pchembl_compared += 1
            except (TypeError, ValueError):
                chembl_p_float = None

        try:
            std = standardize_smiles(record.get("canonical_smiles", ""))
        except StandardizationError as exc:
            standardization_failures += 1
            key = str(exc).split(":")[0][:60]
            parse_failures[key] = parse_failures.get(key, 0) + 1
            continue

        year = record.get("document_year")
        curated.append(
            CuratedRecord(
                activity_id=int(record["activity_id"]),
                molecule_chembl_id=record.get("molecule_chembl_id", ""),
                parent_molecule_chembl_id=record.get("parent_molecule_chembl_id")
                or record.get("molecule_chembl_id", ""),
                assay_chembl_id=record.get("assay_chembl_id", ""),
                document_chembl_id=record.get("document_chembl_id"),
                document_year=int(year) if year else None,
                original_smiles=record.get("canonical_smiles", ""),
                standardized_smiles=std.smiles,
                inchikey=std.inchikey,
                ic50_nm=ic50,
                pic50=round(pic50, 4),
                chembl_pchembl_value=chembl_p_float,
                assay_description=(record.get("assay_description") or "")[:300] or None,
                had_multiple_fragments=std.had_multiple_fragments,
                was_charged=std.was_charged,
                has_stereocentres=std.has_stereocentres,
            )
        )

    funnel.add(
        "pIC50 within physical range",
        kept=len(after_value) - out_of_range,
        dropped=out_of_range,
        reason=f"pIC50 must lie in [{config.PIC50_MIN}, {config.PIC50_MAX}]",
    )
    funnel.add(
        "RDKit standardization",
        kept=len(curated),
        dropped=standardization_failures,
        reason="parse, clean, strip salts, neutralise, whitelist elements; stereochemistry retained",
        detail=parse_failures,
    )

    stats = {
        "pchembl_crosscheck": {
            "records_compared": pchembl_compared,
            "max_abs_difference": round(max_pchembl_delta, 4),
            "tolerance": config.PCHEMBL_CROSSCHECK_TOLERANCE,
            "within_tolerance": max_pchembl_delta <= config.PCHEMBL_CROSSCHECK_TOLERANCE,
        }
    }
    return curated, stats


# ==========================================================================
# Stage 3 — replicate aggregation (D6)
# ==========================================================================


@dataclass
class AggregatedCompound:
    """One structure, one label, with its full measurement provenance."""

    standardized_smiles: str
    inchikey: str
    pic50: float
    n_measurements: int
    pic50_min: float
    pic50_max: float
    pic50_range: float
    pic50_std: float | None
    is_discordant: bool
    molecule_chembl_ids: list[str]
    activity_ids: list[int]
    assay_chembl_ids: list[str]
    document_chembl_ids: list[str]
    earliest_document_year: int | None
    representative_molecule_chembl_id: str


def _median(values: list[float]) -> float:
    ordered = sorted(values)
    n = len(ordered)
    mid = n // 2
    if n % 2:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2.0


def _stdev(values: list[float]) -> float | None:
    n = len(values)
    if n < 2:
        return None
    mean = sum(values) / n
    return math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1))


def aggregate_replicates(
    records: Iterable[CuratedRecord],
    funnel: ExclusionFunnel | None = None,
    discordance_threshold: float = config.DISCORDANCE_LOG_THRESHOLD,
) -> tuple[list[AggregatedCompound], list[AggregatedCompound], dict[str, Any]]:
    """Collapse replicate measurements to one label per structure.

    Grouping key is the **standardized canonical SMILES**, not the ChEMBL
    molecule id: the same parent is registered under several ids (different
    salts, separate depositions) and grouping on the id would leave duplicates
    free to straddle the train/test boundary.

    Aggregation is the **median** and the discordance rule is pre-specified
    (DECISIONS.md D6). We never select the most potent replicate.

    Returns (kept, discordant, stats).
    """
    groups: dict[str, list[CuratedRecord]] = {}
    for record in records:
        groups.setdefault(record.standardized_smiles, []).append(record)

    kept: list[AggregatedCompound] = []
    discordant: list[AggregatedCompound] = []

    for smiles, group in groups.items():
        values = [r.pic50 for r in group]
        spread = max(values) - min(values)
        years = [r.document_year for r in group if r.document_year]
        compound = AggregatedCompound(
            standardized_smiles=smiles,
            inchikey=group[0].inchikey,
            pic50=round(_median(values), 4),
            n_measurements=len(values),
            pic50_min=round(min(values), 4),
            pic50_max=round(max(values), 4),
            pic50_range=round(spread, 4),
            pic50_std=round(s, 4) if (s := _stdev(values)) is not None else None,
            is_discordant=spread > discordance_threshold,
            molecule_chembl_ids=sorted({r.molecule_chembl_id for r in group}),
            activity_ids=sorted(r.activity_id for r in group),
            assay_chembl_ids=sorted({r.assay_chembl_id for r in group}),
            document_chembl_ids=sorted({r.document_chembl_id for r in group if r.document_chembl_id}),
            earliest_document_year=min(years) if years else None,
            representative_molecule_chembl_id=sorted(
                {r.parent_molecule_chembl_id for r in group}
            )[0],
        )
        (discordant if compound.is_discordant else kept).append(compound)

    kept.sort(key=lambda c: c.standardized_smiles)
    discordant.sort(key=lambda c: c.standardized_smiles)

    replicated = [c for c in kept + discordant if c.n_measurements > 1]
    stats = {
        "distinct_structures": len(groups),
        "compounds_kept": len(kept),
        "compounds_discordant": len(discordant),
        "compounds_with_replicates": len(replicated),
        "median_replicate_count": round(_median([c.n_measurements for c in kept + discordant]), 2)
        if groups
        else 0,
        "median_replicate_range_log_units": round(
            _median([c.pic50_range for c in replicated]), 4
        )
        if replicated
        else None,
        "discordance_threshold_log_units": discordance_threshold,
    }

    total_measurements = sum(len(g) for g in groups.values())
    stats["total_measurements"] = total_measurements

    if funnel is not None:
        funnel.add(
            "Replicate aggregation (median per structure)",
            kept=len(groups),
            dropped=0,
            reason=(
                f"{total_measurements} measurements grouped by standardized canonical SMILES "
                f"into {len(groups)} distinct structures (records != compounds)"
            ),
        )
        funnel.add(
            "Discordance filter",
            kept=len(kept),
            dropped=len(discordant),
            reason=(
                f"compounds whose replicate pIC50 range exceeds {discordance_threshold} log units "
                "are not measuring one quantity; excluded from the primary set, retained for sensitivity analysis"
            ),
        )

    return kept, discordant, stats
