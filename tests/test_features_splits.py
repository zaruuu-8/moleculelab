"""Tests for fingerprints, scaffolds, splits and leakage prevention.

Required by BRIEF.md section 5: deterministic fingerprints, scaffold
extraction including acyclic cases, no parent/scaffold overlap, no
preprocessing fitted on test data.
"""

from __future__ import annotations

import numpy as np
import pytest

from moleculelab import config
from moleculelab.features import (
    assign_scaffolds,
    bemis_murcko_scaffold,
    bulk_tanimoto,
    featurize_smiles,
    fingerprint_array,
    fingerprint_spec,
    generic_scaffold,
    mol_from_smiles,
    morgan_fingerprint,
    on_bits,
    tanimoto,
)
from moleculelab.splits import (
    LeakageError,
    SplitManifest,
    assert_no_leakage,
    grouped_cv_folds,
    random_split,
    scaffold_group_split,
)

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
GEFITINIB_LIKE = "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"
ETHANOL = "CCO"
HEXANE = "CCCCCC"
ACETIC_ACID = "CC(=O)O"


# ==========================================================================
# Fingerprint determinism
# ==========================================================================


def test_fingerprint_is_deterministic_within_process():
    a = fingerprint_array(mol_from_smiles(GEFITINIB_LIKE))
    b = fingerprint_array(mol_from_smiles(GEFITINIB_LIKE))
    assert np.array_equal(a, b)


def test_fingerprint_determinism_across_repeated_featurisation():
    """The same molecule must give identical bits however it is batched."""
    single = featurize_smiles([GEFITINIB_LIKE])[0]
    in_batch = featurize_smiles([ASPIRIN, GEFITINIB_LIKE, ETHANOL])[1]
    assert np.array_equal(single, in_batch)


def test_fingerprint_shape_and_dtype():
    matrix = featurize_smiles([ASPIRIN, ETHANOL])
    assert matrix.shape == (2, config.MORGAN_NBITS)
    assert matrix.dtype == np.uint8
    assert set(np.unique(matrix)).issubset({0, 1})


def test_fingerprint_empty_input():
    matrix = featurize_smiles([])
    assert matrix.shape == (0, config.MORGAN_NBITS)


def test_different_molecules_give_different_fingerprints():
    a = fingerprint_array(mol_from_smiles(ASPIRIN))
    b = fingerprint_array(mol_from_smiles(HEXANE))
    assert not np.array_equal(a, b)


def test_fingerprint_spec_matches_config():
    """The spec embedded in artifacts must not drift from the real settings."""
    spec = fingerprint_spec()
    assert spec["radius"] == config.MORGAN_RADIUS
    assert spec["n_bits"] == config.MORGAN_NBITS
    assert spec["include_chirality"] == config.MORGAN_USE_CHIRALITY


def test_on_bits_matches_dense_array():
    bits = on_bits(ASPIRIN)
    dense = fingerprint_array(mol_from_smiles(ASPIRIN))
    assert sorted(bits) == sorted(np.flatnonzero(dense).tolist())


def test_fingerprint_distinguishes_enantiomers_with_chirality_on():
    """With includeChirality=True, stereoisomers must differ."""
    r_fp = fingerprint_array(mol_from_smiles("C[C@H](N)C(=O)O"))
    s_fp = fingerprint_array(mol_from_smiles("C[C@@H](N)C(=O)O"))
    assert not np.array_equal(r_fp, s_fp)


# ==========================================================================
# Tanimoto similarity
# ==========================================================================


def test_tanimoto_self_similarity_is_one():
    fp = morgan_fingerprint(mol_from_smiles(ASPIRIN))
    assert tanimoto(fp, fp) == pytest.approx(1.0)


def test_tanimoto_is_symmetric_and_bounded():
    fp_a = morgan_fingerprint(mol_from_smiles(ASPIRIN))
    fp_b = morgan_fingerprint(mol_from_smiles(GEFITINIB_LIKE))
    forward, backward = tanimoto(fp_a, fp_b), tanimoto(fp_b, fp_a)
    assert forward == pytest.approx(backward)
    assert 0.0 <= forward <= 1.0


def test_bulk_tanimoto_matches_pairwise():
    query = morgan_fingerprint(mol_from_smiles(ASPIRIN))
    refs = [morgan_fingerprint(mol_from_smiles(s)) for s in (ETHANOL, GEFITINIB_LIKE, ASPIRIN)]
    bulk = bulk_tanimoto(query, refs)
    pairwise = np.asarray([tanimoto(query, r) for r in refs])
    assert np.allclose(bulk, pairwise)
    assert bulk[-1] == pytest.approx(1.0)


def test_bulk_tanimoto_empty_reference():
    query = morgan_fingerprint(mol_from_smiles(ASPIRIN))
    assert bulk_tanimoto(query, []).shape == (0,)


# ==========================================================================
# Scaffolds, including the acyclic case the brief calls out
# ==========================================================================


def test_scaffold_of_aromatic_molecule():
    assert bemis_murcko_scaffold(ASPIRIN) == "c1ccccc1"


def test_scaffold_strips_side_chains_so_analogues_share_a_key():
    """Two para-substituted anilines must collapse to the same scaffold."""
    a = bemis_murcko_scaffold("CCCc1ccc(N)cc1")
    b = bemis_murcko_scaffold("CCCCCCc1ccc(N)cc1")
    assert a == b


def test_acyclic_molecules_get_the_explicit_pooled_key():
    """RDKit returns '' for ring-free molecules; we must not treat that as a
    unique scaffold per compound (DECISIONS.md D7)."""
    for smiles in (ETHANOL, HEXANE, ACETIC_ACID, "CCCCN"):
        assert bemis_murcko_scaffold(smiles) == config.ACYCLIC_SCAFFOLD_KEY


def test_all_acyclic_molecules_share_one_group():
    assignments = assign_scaffolds([ETHANOL, HEXANE, ACETIC_ACID])
    assert len({a.scaffold for a in assignments}) == 1
    assert all(a.is_acyclic for a in assignments)


def test_scaffold_is_deterministic():
    first = [bemis_murcko_scaffold(GEFITINIB_LIKE) for _ in range(5)]
    assert len(set(first)) == 1


def test_generic_scaffold_merges_heteroatom_variants():
    """Benzene and pyridine rings share one generic (all-carbon) topology."""
    assert generic_scaffold("c1ccccc1C") == generic_scaffold("c1ccncc1C")


def test_scaffold_rejects_invalid_smiles():
    with pytest.raises(ValueError):
        bemis_murcko_scaffold("not_a_molecule")


# ==========================================================================
# Split integrity — the core leakage tests
# ==========================================================================


def _toy_dataset(n_groups: int = 40, per_group: int = 6):
    """Synthetic compounds with known scaffold groups."""
    smiles, scaffolds = [], []
    for g in range(n_groups):
        for i in range(per_group):
            smiles.append(f"MOL_{g}_{i}")
            scaffolds.append(f"SCAFFOLD_{g}")
    return smiles, scaffolds


def test_scaffold_split_assigns_every_compound_exactly_once():
    smiles, scaffolds = _toy_dataset()
    manifest = scaffold_group_split(smiles, scaffolds)
    assert set(manifest.assignment) == set(smiles)
    assert sum(manifest.counts.values()) == len(smiles)


def test_scaffold_split_has_no_compound_overlap():
    smiles, scaffolds = _toy_dataset()
    manifest = scaffold_group_split(smiles, scaffolds)
    audit = assert_no_leakage(manifest)
    assert audit["compound_overlap"] == 0


def test_scaffold_split_has_no_scaffold_overlap():
    """The property the whole evaluation rests on."""
    smiles, scaffolds = _toy_dataset()
    manifest = scaffold_group_split(smiles, scaffolds)
    audit = assert_no_leakage(manifest)
    assert all(count == 0 for count in audit["scaffold_overlap_by_pair"].values())


def test_scaffold_split_keeps_whole_groups_together():
    smiles, scaffolds = _toy_dataset()
    manifest = scaffold_group_split(smiles, scaffolds)
    by_scaffold: dict[str, set[str]] = {}
    for compound, split in manifest.assignment.items():
        by_scaffold.setdefault(manifest.scaffold_of[compound], set()).add(split)
    assert all(len(v) == 1 for v in by_scaffold.values())


def test_scaffold_split_approximates_target_fractions():
    smiles, scaffolds = _toy_dataset(n_groups=60, per_group=5)
    manifest = scaffold_group_split(smiles, scaffolds)
    n = len(smiles)
    for name, target in config.SPLIT_FRACTIONS.items():
        realised = manifest.counts[name] / n
        assert abs(realised - target) < 0.08, f"{name}: {realised:.3f} vs {target}"


def test_scaffold_split_is_reproducible_with_the_same_seed():
    smiles, scaffolds = _toy_dataset()
    first = scaffold_group_split(smiles, scaffolds, seed=123)
    second = scaffold_group_split(smiles, scaffolds, seed=123)
    assert first.assignment == second.assignment


def test_scaffold_split_changes_with_a_different_seed():
    smiles, scaffolds = _toy_dataset()
    first = scaffold_group_split(smiles, scaffolds, seed=1)
    second = scaffold_group_split(smiles, scaffolds, seed=2)
    assert first.assignment != second.assignment


def test_scaffold_split_rejects_mismatched_lengths():
    with pytest.raises(ValueError):
        scaffold_group_split(["A", "B"], ["S1"])


def test_scaffold_split_rejects_fractions_that_do_not_sum_to_one():
    smiles, scaffolds = _toy_dataset(n_groups=5)
    with pytest.raises(ValueError):
        scaffold_group_split(smiles, scaffolds, fractions={"train": 0.5, "test": 0.2})


def test_leakage_detector_catches_a_deliberately_broken_split():
    """Negative control: the assertion must actually fire."""
    bad = SplitManifest(
        strategy="bemis_murcko_deliberately_broken",
        seed=0,
        fractions=dict(config.SPLIT_FRACTIONS),
        assignment={"A": "train", "B": "test"},
        scaffold_of={"A": "SHARED", "B": "SHARED"},  # same scaffold, both sides
    )
    with pytest.raises(LeakageError, match="scaffold overlap"):
        assert_no_leakage(bad)


def test_random_split_is_labelled_as_contrast_only():
    smiles, scaffolds = _toy_dataset()
    manifest = random_split(smiles, scaffolds)
    assert manifest.strategy == "random_compound_level"
    assert any("SECONDARY" in note for note in manifest.notes)


def test_random_split_does_leak_scaffolds_as_expected():
    """Documents why the random split is not the headline number."""
    smiles, scaffolds = _toy_dataset()
    manifest = random_split(smiles, scaffolds)
    scaffolds_by_split: dict[str, set[str]] = {}
    for compound, split in manifest.assignment.items():
        scaffolds_by_split.setdefault(split, set()).add(manifest.scaffold_of[compound])
    overlap = scaffolds_by_split["train"] & scaffolds_by_split["test"]
    assert overlap, "a random split on grouped data is expected to share scaffolds"


# ==========================================================================
# Grouped cross-validation
# ==========================================================================


def test_grouped_cv_covers_every_index_exactly_once_across_folds():
    smiles, scaffolds = _toy_dataset(n_groups=25, per_group=4)
    scaffold_of = dict(zip(smiles, scaffolds))
    folds = grouped_cv_folds(smiles, scaffold_of, n_folds=5)
    held_out = np.concatenate([test for _, test in folds])
    assert sorted(held_out.tolist()) == list(range(len(smiles)))


def test_grouped_cv_train_and_test_are_disjoint():
    smiles, scaffolds = _toy_dataset(n_groups=25, per_group=4)
    scaffold_of = dict(zip(smiles, scaffolds))
    for train_idx, test_idx in grouped_cv_folds(smiles, scaffold_of, n_folds=5):
        assert not set(train_idx.tolist()) & set(test_idx.tolist())


def test_grouped_cv_never_splits_a_scaffold_group_across_a_fold():
    """Selection must also be judged on unseen scaffolds."""
    smiles, scaffolds = _toy_dataset(n_groups=25, per_group=4)
    scaffold_of = dict(zip(smiles, scaffolds))
    for train_idx, test_idx in grouped_cv_folds(smiles, scaffold_of, n_folds=5):
        train_scaffolds = {scaffold_of[smiles[i]] for i in train_idx}
        test_scaffolds = {scaffold_of[smiles[i]] for i in test_idx}
        assert not train_scaffolds & test_scaffolds


def test_grouped_cv_is_reproducible():
    smiles, scaffolds = _toy_dataset(n_groups=20, per_group=3)
    scaffold_of = dict(zip(smiles, scaffolds))
    a = grouped_cv_folds(smiles, scaffold_of, n_folds=4, seed=7)
    b = grouped_cv_folds(smiles, scaffold_of, n_folds=4, seed=7)
    for (_, ta), (_, tb) in zip(a, b):
        assert np.array_equal(ta, tb)
