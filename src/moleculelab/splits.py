"""Data splitting: scaffold-grouped partitions and the leakage assertions.

The split is the single most consequential choice in a retrospective QSAR
benchmark. A random split on a target like EGFR produces an impressive,
meaningless number. This module builds the honest split, freezes it to a
manifest, and then *proves* the properties it claims.

See DECISIONS.md D7.
"""

from __future__ import annotations

import random
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np

from . import config


class LeakageError(AssertionError):
    """A split failed its own integrity check. Always fatal."""


@dataclass
class SplitManifest:
    """The frozen record of which compound went where, and why."""

    strategy: str
    seed: int
    fractions: dict[str, float]
    assignment: dict[str, str]  # standardized_smiles -> split name
    scaffold_of: dict[str, str]  # standardized_smiles -> scaffold
    group_sizes: dict[str, int] = field(default_factory=dict)
    counts: dict[str, int] = field(default_factory=dict)
    scaffold_counts: dict[str, int] = field(default_factory=dict)
    acyclic_count: int = 0
    notes: list[str] = field(default_factory=list)

    def indices(self, smiles_order: Sequence[str], split: str) -> np.ndarray:
        """Positional indices of one split within a given row ordering."""
        return np.asarray(
            [i for i, s in enumerate(smiles_order) if self.assignment.get(s) == split],
            dtype=np.int64,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "strategy": self.strategy,
            "seed": self.seed,
            "fractions": self.fractions,
            "counts": self.counts,
            "scaffold_counts": self.scaffold_counts,
            "acyclic_count": self.acyclic_count,
            "n_groups": len(self.group_sizes),
            "largest_groups": sorted(
                self.group_sizes.items(), key=lambda kv: -kv[1]
            )[:15],
            "notes": self.notes,
            "assignment": self.assignment,
            "scaffold_of": self.scaffold_of,
        }


def scaffold_group_split(
    smiles: Sequence[str],
    scaffolds: Sequence[str],
    fractions: dict[str, float] | None = None,
    seed: int = config.SPLIT_SEED,
) -> SplitManifest:
    """Partition compounds so that no scaffold spans two splits.

    Algorithm: sort scaffold groups by descending size (ties broken by a
    seeded shuffle for reproducible determinism), then greedily place each
    whole group into whichever split is furthest below its target quota.

    Why largest-first: the size distribution is extremely skewed — a handful of
    privileged scaffolds hold hundreds of compounds each. Placing those first
    is what lets the remaining small groups fine-tune the proportions. Random
    group assignment would routinely drop a 400-compound group into the test
    split and blow the 15% target to 40%.

    Why whole groups: splitting a group is precisely the leakage we are
    preventing, so a group is never divided, and the realised fractions are
    therefore approximate. The actual counts are recorded, not the targets.
    """
    if len(smiles) != len(scaffolds):
        raise ValueError("smiles and scaffolds must be the same length")
    fractions = dict(fractions or config.SPLIT_FRACTIONS)
    total_fraction = sum(fractions.values())
    if abs(total_fraction - 1.0) > 1e-9:
        raise ValueError(f"fractions must sum to 1.0, got {total_fraction}")

    groups: dict[str, list[str]] = defaultdict(list)
    for compound, scaffold in zip(smiles, scaffolds):
        groups[scaffold].append(compound)

    rng = random.Random(seed)
    group_items = sorted(groups.items(), key=lambda kv: kv[0])  # deterministic base order
    rng.shuffle(group_items)
    group_items.sort(key=lambda kv: -len(kv[1]))  # stable: shuffle breaks size ties

    n_total = len(smiles)
    quotas = {name: frac * n_total for name, frac in fractions.items()}
    filled = {name: 0 for name in fractions}
    assignment: dict[str, str] = {}

    for scaffold, members in group_items:
        # Deficit = how far below quota, normalised so that a split with a
        # small quota is not permanently starved by one with a large quota.
        target = max(
            fractions,
            key=lambda name: (quotas[name] - filled[name]) / max(quotas[name], 1.0),
        )
        for compound in members:
            assignment[compound] = target
        filled[target] += len(members)

    scaffold_of = dict(zip(smiles, scaffolds))
    counts = {name: filled[name] for name in fractions}
    scaffold_counts = {
        name: len({scaffold_of[s] for s, sp in assignment.items() if sp == name})
        for name in fractions
    }
    acyclic = sum(1 for s in scaffolds if s == config.ACYCLIC_SCAFFOLD_KEY)

    manifest = SplitManifest(
        strategy="bemis_murcko_scaffold_group_greedy_largest_first",
        seed=seed,
        fractions=fractions,
        assignment=assignment,
        scaffold_of=scaffold_of,
        group_sizes={k: len(v) for k, v in groups.items()},
        counts=counts,
        scaffold_counts=scaffold_counts,
        acyclic_count=acyclic,
        notes=[
            "Whole scaffold groups are assigned, so realised fractions are approximate.",
            f"{acyclic} acyclic compounds share the single group "
            f"'{config.ACYCLIC_SCAFFOLD_KEY}' and therefore never straddle splits.",
            "Realised counts, not target fractions, are what the evaluation reports.",
        ],
    )
    assert_no_leakage(manifest)
    return manifest


def random_split(
    smiles: Sequence[str],
    scaffolds: Sequence[str],
    fractions: dict[str, float] | None = None,
    seed: int = config.SPLIT_SEED,
) -> SplitManifest:
    """A compound-level random split, for contrast only (D7).

    This is **not** the headline evaluation. It exists so the report can
    quantify how much of a random-split score is interpolation within analogue
    series rather than transferable structure-activity learning.
    """
    fractions = dict(fractions or config.SPLIT_FRACTIONS)
    order = list(smiles)
    rng = random.Random(seed)
    rng.shuffle(order)

    n = len(order)
    n_train = int(round(fractions["train"] * n))
    n_valid = int(round(fractions["valid"] * n))
    assignment: dict[str, str] = {}
    for i, compound in enumerate(order):
        if i < n_train:
            assignment[compound] = "train"
        elif i < n_train + n_valid:
            assignment[compound] = "valid"
        else:
            assignment[compound] = "test"

    scaffold_of = dict(zip(smiles, scaffolds))
    counts: dict[str, int] = defaultdict(int)
    for split in assignment.values():
        counts[split] += 1

    return SplitManifest(
        strategy="random_compound_level",
        seed=seed,
        fractions=fractions,
        assignment=assignment,
        scaffold_of=scaffold_of,
        group_sizes={},
        counts=dict(counts),
        scaffold_counts={
            name: len({scaffold_of[s] for s, sp in assignment.items() if sp == name})
            for name in fractions
        },
        acyclic_count=sum(1 for s in scaffolds if s == config.ACYCLIC_SCAFFOLD_KEY),
        notes=[
            "SECONDARY COMPARISON ONLY — scaffolds deliberately span splits here.",
            "Any performance advantage over the scaffold split is a measure of leakage, "
            "not of model quality.",
        ],
    )


# --------------------------------------------------------------------------
# Integrity assertions
# --------------------------------------------------------------------------


def assert_no_leakage(manifest: SplitManifest) -> dict[str, Any]:
    """Prove the two properties a scaffold split must have.

    1. No standardized structure appears in more than one split. (Guaranteed by
       the dict, but asserted because an upstream change to the grouping key
       could silently reintroduce duplicates.)
    2. No scaffold appears in more than one split.

    Raises LeakageError rather than returning a flag: a leaking split must not
    be able to reach the evaluation stage.
    """
    by_split: dict[str, set[str]] = defaultdict(set)
    for compound, split in manifest.assignment.items():
        by_split[split].add(compound)

    names = sorted(by_split)
    for i, left in enumerate(names):
        for right in names[i + 1 :]:
            overlap = by_split[left] & by_split[right]
            if overlap:
                raise LeakageError(
                    f"{len(overlap)} compound(s) in both '{left}' and '{right}'"
                )

    scaffolds_by_split: dict[str, set[str]] = defaultdict(set)
    for compound, split in manifest.assignment.items():
        scaffolds_by_split[split].add(manifest.scaffold_of[compound])

    scaffold_overlaps: dict[str, int] = {}
    for i, left in enumerate(names):
        for right in names[i + 1 :]:
            overlap = scaffolds_by_split[left] & scaffolds_by_split[right]
            scaffold_overlaps[f"{left}|{right}"] = len(overlap)

    if manifest.strategy.startswith("bemis_murcko") and any(scaffold_overlaps.values()):
        offending = {k: v for k, v in scaffold_overlaps.items() if v}
        raise LeakageError(f"scaffold overlap in a scaffold split: {offending}")

    return {
        "compound_overlap": 0,
        "scaffold_overlap_by_pair": scaffold_overlaps,
        "splits_checked": names,
    }


def grouped_cv_folds(
    smiles: Sequence[str],
    scaffold_of: dict[str, str],
    n_folds: int = config.CV_FOLDS,
    seed: int = config.SPLIT_SEED,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Scaffold-grouped k-fold indices for model selection on the training set.

    Same principle as the outer split: whole scaffold groups move together, so
    hyper-parameter selection is also judged on unseen scaffolds. Selecting
    with plain KFold here would pick the hyper-parameters that interpolate
    best, which is the wrong objective.
    """
    groups: dict[str, list[int]] = defaultdict(list)
    for index, compound in enumerate(smiles):
        groups[scaffold_of[compound]].append(index)

    group_items = sorted(groups.items(), key=lambda kv: kv[0])
    rng = random.Random(seed)
    rng.shuffle(group_items)
    group_items.sort(key=lambda kv: -len(kv[1]))

    fold_members: list[list[int]] = [[] for _ in range(n_folds)]
    for _, members in group_items:
        smallest = min(range(n_folds), key=lambda i: len(fold_members[i]))
        fold_members[smallest].extend(members)

    all_indices = np.arange(len(smiles), dtype=np.int64)
    folds: list[tuple[np.ndarray, np.ndarray]] = []
    for held_out in fold_members:
        test_idx = np.asarray(sorted(held_out), dtype=np.int64)
        mask = np.ones(len(smiles), dtype=bool)
        mask[test_idx] = False
        folds.append((all_indices[mask], test_idx))
    return folds


def similarity_distribution_across_splits(
    train_fps: Sequence[Any],
    other_fps: Sequence[Any],
) -> dict[str, float]:
    """Max-similarity-to-training profile for a held-out split.

    Reported so a reviewer can see that the scaffold split actually produced
    chemically distant test compounds, rather than taking the word 'scaffold
    split' on trust.
    """
    from .features import bulk_tanimoto

    if not other_fps or not train_fps:
        return {}
    max_sims = np.asarray(
        [bulk_tanimoto(fp, train_fps).max() for fp in other_fps], dtype=np.float64
    )
    return {
        "n": int(max_sims.size),
        "mean_max_tanimoto": round(float(max_sims.mean()), 4),
        "median_max_tanimoto": round(float(np.median(max_sims)), 4),
        "p10_max_tanimoto": round(float(np.percentile(max_sims, 10)), 4),
        "p90_max_tanimoto": round(float(np.percentile(max_sims, 90)), 4),
        "fraction_above_0.85": round(float((max_sims >= 0.85).mean()), 4),
        "fraction_below_0.40": round(float((max_sims < 0.40).mean()), 4),
    }
