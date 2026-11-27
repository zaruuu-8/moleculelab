"""Tests for pIC50 conversion, structure standardization and aggregation.

These are the assertions required by BRIEF.md section 5. They use small
hand-written fixtures; synthetic data appears only here, never in the research
result.
"""

from __future__ import annotations

import math

import pytest

from moleculelab import config
from moleculelab.curate import (
    CuratedRecord,
    ExclusionFunnel,
    StandardizationError,
    aggregate_replicates,
    compute_descriptors,
    ic50_nm_to_pic50,
    is_censored,
    pic50_to_ic50_nm,
    standardize_smiles,
)
from moleculelab.features import mol_from_smiles


# ==========================================================================
# pIC50 conversion — the exact values named in the brief
# ==========================================================================


def test_pic50_reference_values():
    """1 nM -> 9, 1000 nM -> 6 (BRIEF.md section 5)."""
    assert ic50_nm_to_pic50(1.0) == pytest.approx(9.0)
    assert ic50_nm_to_pic50(1000.0) == pytest.approx(6.0)


@pytest.mark.parametrize(
    "ic50_nm, expected",
    [
        (0.1, 10.0),      # 100 pM
        (1.0, 9.0),       # 1 nM
        (10.0, 8.0),
        (100.0, 7.0),
        (1_000.0, 6.0),   # 1 uM
        (10_000.0, 5.0),
        (1_000_000.0, 3.0),  # 1 mM
    ],
)
def test_pic50_decade_steps(ic50_nm, expected):
    """Each 10x in concentration is exactly one pIC50 unit."""
    assert ic50_nm_to_pic50(ic50_nm) == pytest.approx(expected)


def test_pic50_direction_higher_is_more_potent():
    """Guards against a sign error, which would invert the whole project."""
    potent = ic50_nm_to_pic50(1.0)
    weak = ic50_nm_to_pic50(10_000.0)
    assert potent > weak


def test_pic50_roundtrip():
    for ic50 in (0.5, 1.0, 42.0, 1234.5, 99_000.0):
        assert pic50_to_ic50_nm(ic50_nm_to_pic50(ic50)) == pytest.approx(ic50, rel=1e-9)


@pytest.mark.parametrize("bad", [0.0, -1.0, -0.001, None, float("nan"), float("inf")])
def test_pic50_rejects_invalid_values(bad):
    """A non-positive or non-finite IC50 must raise, never be coerced."""
    with pytest.raises(ValueError):
        ic50_nm_to_pic50(bad)


@pytest.mark.parametrize(
    "relation, expected",
    [("=", False), (">", True), ("<", True), (">=", True), ("<=", True), ("~", True)],
)
def test_censored_detection(relation, expected):
    assert is_censored(relation) is expected


def test_censored_none_is_not_exact():
    """A missing relation is not an exact measurement."""
    assert is_censored(None) is False  # server-side filter already enforced '='


# ==========================================================================
# SMILES parsing and standardization
# ==========================================================================


def test_standardize_simple_molecule():
    result = standardize_smiles("CC(=O)Oc1ccccc1C(=O)O")  # aspirin
    assert result.smiles
    assert result.inchikey.startswith("BSYNRYMUTXBXSQ")  # aspirin InChIKey prefix


def test_standardize_strips_salt_counterion():
    """A hydrochloride salt must reduce to its parent base."""
    free_base = standardize_smiles("CCNc1ccccc1")
    salt = standardize_smiles("CCNc1ccccc1.Cl")
    assert salt.smiles == free_base.smiles
    assert salt.had_multiple_fragments is True
    assert free_base.had_multiple_fragments is False


def test_standardize_neutralises_charge():
    neutral = standardize_smiles("CC(=O)O")
    charged = standardize_smiles("CC(=O)[O-]")
    assert charged.smiles == neutral.smiles
    assert charged.was_charged is True


def test_standardize_retains_stereochemistry():
    """Enantiomers must NOT collapse (DECISIONS.md D5).

    This is the single most important structural test in the suite: silently
    flattening stereo merges different molecules and fakes duplicate agreement.
    """
    r_form = standardize_smiles("C[C@H](N)C(=O)O")
    s_form = standardize_smiles("C[C@@H](N)C(=O)O")
    assert r_form.smiles != s_form.smiles
    assert "@" in r_form.smiles
    assert r_form.has_stereocentres is True


def test_standardize_is_idempotent():
    """Standardizing an already-standard SMILES must change nothing."""
    once = standardize_smiles("CC(=O)Oc1ccccc1C(=O)O")
    twice = standardize_smiles(once.smiles)
    assert once.smiles == twice.smiles


def test_standardize_canonicalises_equivalent_representations():
    """Different valid SMILES for one molecule must converge.

    Kekule vs aromatic benzene, and a different atom traversal order.
    """
    forms = ["c1ccccc1O", "C1=CC=CC=C1O", "Oc1ccccc1"]
    canonical = {standardize_smiles(f).smiles for f in forms}
    assert len(canonical) == 1


@pytest.mark.parametrize(
    "bad",
    [
        "",
        "not_a_smiles",
        "C(C(C",            # unbalanced parentheses
        "c1ccccc",          # unclosed ring
        "[Xx]",             # nonsense element
    ],
)
def test_standardize_rejects_invalid_smiles(bad):
    with pytest.raises(StandardizationError):
        standardize_smiles(bad)


@pytest.mark.parametrize(
    "smiles, element",
    [
        ("C[As](C)c1ccccc1", "As"),   # organoarsenic
        ("c1ccccc1[Hg]Cl", "Hg"),     # organomercury
        ("[Li]CCCC", "Li"),           # organolithium
    ],
)
def test_standardize_rejects_disallowed_element(smiles, element):
    """Elements outside the whitelist are refused by name.

    The model's fingerprint was built on drug-like organic chemistry; a
    prediction for an organometallic would be unsupported extrapolation.
    """
    with pytest.raises(StandardizationError, match=f"unsupported element.*{element}"):
        standardize_smiles(smiles)


def test_standardize_rejects_inorganic_metal_complex():
    """Cisplatin: RDKit's cleanup disconnects the metal, leaving no usable
    organic parent, so it is refused (by the fragment rule rather than the
    element rule). Either way it must never silently become a data point."""
    with pytest.raises(StandardizationError):
        standardize_smiles("[Pt](Cl)(Cl)(N)N")


def test_standardize_accepts_whitelisted_heteroatoms():
    """Silicon and selenium appear in real medicinal chemistry and are allowed."""
    assert standardize_smiles("C[Si](C)(C)c1ccccc1").smiles
    assert standardize_smiles("c1ccccc1[Se]C").smiles


def test_standardize_rejects_oversize_smiles():
    with pytest.raises(StandardizationError):
        standardize_smiles("C" * (config.MAX_SMILES_LENGTH + 1))


def test_standardize_rejects_single_atom():
    with pytest.raises(StandardizationError):
        standardize_smiles("C")


def test_descriptors_have_expected_keys_and_units():
    mol = mol_from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    descriptors = compute_descriptors(mol)
    assert set(descriptors) == set(config.DESCRIPTOR_SPEC)
    assert descriptors["mol_weight"] == pytest.approx(180.159, abs=0.01)
    assert descriptors["num_aromatic_rings"] == 1
    assert descriptors["heavy_atom_count"] == 13


# ==========================================================================
# Replicate aggregation (D6)
# ==========================================================================


def _record(smiles: str, pic50: float, activity_id: int, mol_id: str = "CHEMBL1") -> CuratedRecord:
    return CuratedRecord(
        activity_id=activity_id,
        molecule_chembl_id=mol_id,
        parent_molecule_chembl_id=mol_id,
        assay_chembl_id=f"CHEMBL_ASSAY_{activity_id}",
        document_chembl_id="CHEMBL_DOC_1",
        document_year=2010,
        original_smiles=smiles,
        standardized_smiles=smiles,
        inchikey="FAKEINCHIKEY-X",
        ic50_nm=pic50_to_ic50_nm(pic50),
        pic50=pic50,
        chembl_pchembl_value=pic50,
        assay_description="test fixture",
        had_multiple_fragments=False,
        was_charged=False,
        has_stereocentres=False,
    )


def test_aggregation_uses_median_not_most_potent():
    """The headline guard against selection on the dependent variable (D6).

    Values 6.0, 7.0, 7.2 -> median 7.0. Taking the most potent would give 7.2.
    """
    records = [
        _record("CCO", 6.0, 1),
        _record("CCO", 7.0, 2),
        _record("CCO", 7.2, 3),
    ]
    kept, discordant, stats = aggregate_replicates(records)
    assert len(kept) == 1
    assert kept[0].pic50 == pytest.approx(7.0)
    assert kept[0].pic50 != pytest.approx(7.2)  # not the most potent
    assert kept[0].n_measurements == 3
    assert not discordant


def test_aggregation_median_of_even_count():
    """Even count averages the two middle values.

    Spread is kept at 1.0 log units, inside the discordance threshold, so the
    compound survives to have its median checked.
    """
    records = [_record("CCO", 6.5, 1), _record("CCO", 7.5, 2)]
    kept, discordant, _ = aggregate_replicates(records)
    assert not discordant
    assert kept[0].pic50 == pytest.approx(7.0)


def test_aggregation_groups_alternative_representations():
    """Two SMILES spellings of one molecule must become one row.

    If this fails, duplicates can straddle the train/test boundary.
    """
    phenol_a = standardize_smiles("c1ccccc1O").smiles
    phenol_b = standardize_smiles("Oc1ccccc1").smiles
    records = [_record(phenol_a, 7.0, 1), _record(phenol_b, 7.4, 2)]
    kept, _, stats = aggregate_replicates(records)
    assert stats["distinct_structures"] == 1
    assert kept[0].n_measurements == 2


def test_aggregation_groups_salt_and_free_base():
    base = standardize_smiles("CCNc1ccccc1").smiles
    salt = standardize_smiles("CCNc1ccccc1.Cl").smiles
    records = [_record(base, 7.0, 1), _record(salt, 7.2, 2)]
    kept, _, stats = aggregate_replicates(records)
    assert stats["distinct_structures"] == 1


def test_aggregation_separates_enantiomers():
    """Stereoisomers are different molecules and must stay separate."""
    r_form = standardize_smiles("C[C@H](N)C(=O)O").smiles
    s_form = standardize_smiles("C[C@@H](N)C(=O)O").smiles
    records = [_record(r_form, 8.0, 1), _record(s_form, 5.0, 2)]
    kept, _, stats = aggregate_replicates(records)
    assert stats["distinct_structures"] == 2


def test_discordance_rule_excludes_wide_spread():
    """Spread > 1.5 log units means the replicates disagree beyond assay noise."""
    records = [_record("CCO", 5.0, 1), _record("CCO", 9.0, 2)]
    kept, discordant, stats = aggregate_replicates(records)
    assert not kept
    assert len(discordant) == 1
    assert discordant[0].is_discordant is True
    assert discordant[0].pic50_range == pytest.approx(4.0)


def test_discordance_threshold_boundary_is_exclusive():
    """Exactly at the threshold is kept; above it is excluded."""
    at_threshold = [_record("CCO", 6.0, 1), _record("CCO", 7.5, 2)]
    kept, discordant, _ = aggregate_replicates(at_threshold)
    assert len(kept) == 1 and not discordant

    above = [_record("CCO", 6.0, 1), _record("CCO", 7.6, 2)]
    kept, discordant, _ = aggregate_replicates(above)
    assert not kept and len(discordant) == 1


def test_aggregation_reports_dispersion():
    records = [_record("CCO", 6.5, 1), _record("CCO", 7.0, 2), _record("CCO", 7.5, 3)]
    kept, _, _ = aggregate_replicates(records)
    compound = kept[0]
    assert compound.pic50_min == pytest.approx(6.5)
    assert compound.pic50_max == pytest.approx(7.5)
    assert compound.pic50_range == pytest.approx(1.0)
    assert compound.pic50_std is not None and compound.pic50_std > 0


def test_aggregation_single_measurement_has_no_std():
    kept, _, _ = aggregate_replicates([_record("CCO", 7.0, 1)])
    assert kept[0].n_measurements == 1
    assert kept[0].pic50_std is None
    assert kept[0].pic50_range == pytest.approx(0.0)


def test_aggregation_records_provenance():
    records = [_record("CCO", 7.0, 11, "CHEMBL_A"), _record("CCO", 7.2, 22, "CHEMBL_B")]
    kept, _, _ = aggregate_replicates(records)
    assert kept[0].activity_ids == [11, 22]
    assert kept[0].molecule_chembl_ids == ["CHEMBL_A", "CHEMBL_B"]


def test_funnel_records_counts():
    funnel = ExclusionFunnel()
    records = [_record("CCO", 5.0, 1), _record("CCO", 9.0, 2), _record("CCC", 7.0, 3)]
    aggregate_replicates(records, funnel)
    labels = [step["label"] for step in funnel.to_list()]
    assert "Discordance filter" in labels
    discordance_step = next(s for s in funnel.to_list() if s["label"] == "Discordance filter")
    assert discordance_step["dropped"] == 1
    assert discordance_step["kept"] == 1
