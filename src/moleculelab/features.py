"""Molecular featurisation: Morgan fingerprints and Bemis-Murcko scaffolds.

Determinism is a hard requirement here. The same SMILES must produce bit-for-bit
identical features across processes and machines, otherwise the saved model and
the live API disagree and no prediction is reproducible. RDKit's Morgan
generator is deterministic given (radius, nBits, chirality), all pinned in
config and recorded in the run manifest.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Sequence

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

from . import config


# --------------------------------------------------------------------------
# Fingerprints
# --------------------------------------------------------------------------

#: One shared generator. Creating it per molecule is both slower and an easy
#: way to accidentally use mismatched parameters in two places.
_MORGAN_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius=config.MORGAN_RADIUS,
    fpSize=config.MORGAN_NBITS,
    includeChirality=config.MORGAN_USE_CHIRALITY,
)


def fingerprint_spec() -> dict[str, Any]:
    """Exact feature definition, embedded in artifacts so it cannot drift."""
    return {
        "type": "Morgan / ECFP-like circular fingerprint",
        "implementation": "rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator",
        "radius": config.MORGAN_RADIUS,
        "n_bits": config.MORGAN_NBITS,
        "include_chirality": config.MORGAN_USE_CHIRALITY,
        "folded": True,
        "dtype": "uint8 (binary)",
        "note": (
            "Bits are hashed substructure environments, folded into a fixed vector. "
            "A set bit indicates presence of some circular environment, but the mapping "
            "is many-to-one: an individual bit is not a chemical group and carries no "
            "mechanistic meaning on its own."
        ),
    }


def mol_from_smiles(smiles: str) -> Any:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"could not parse SMILES: {smiles!r}")
    return mol


def morgan_fingerprint(mol: Any) -> Any:
    """RDKit ExplicitBitVect, for Tanimoto similarity calculations."""
    return _MORGAN_GENERATOR.GetFingerprint(mol)


def fingerprint_array(mol: Any) -> np.ndarray:
    """Dense uint8 vector of length MORGAN_NBITS, for scikit-learn."""
    fp = morgan_fingerprint(mol)
    arr = np.zeros((config.MORGAN_NBITS,), dtype=np.uint8)
    DataStructs.ConvertToNumpyArray(fp, arr)
    return arr


def featurize_smiles(smiles_list: Sequence[str]) -> np.ndarray:
    """Stack fingerprints into an (n_samples, n_bits) matrix."""
    if not smiles_list:
        return np.zeros((0, config.MORGAN_NBITS), dtype=np.uint8)
    matrix = np.zeros((len(smiles_list), config.MORGAN_NBITS), dtype=np.uint8)
    for index, smiles in enumerate(smiles_list):
        matrix[index] = fingerprint_array(mol_from_smiles(smiles))
    return matrix


def on_bits(smiles: str) -> list[int]:
    """Indices of set bits — used by the UI's bit-vector visualisation."""
    return sorted(morgan_fingerprint(mol_from_smiles(smiles)).GetOnBits())


def bit_environments(smiles: str, max_bits: int = 12) -> list[dict[str, Any]]:
    """Describe which atom environment set each of the first few bits.

    Shown in the Prediction Lab to make the fingerprint concrete rather than
    magical. Explicitly NOT a causal or mechanistic attribution: a folded bit
    can be set by several unrelated environments (hash collision), which is
    exactly why this is presented as 'what set this bit', not 'why it is active'.
    """
    mol = mol_from_smiles(smiles)
    info = rdFingerprintGenerator.AdditionalOutput()
    info.AllocateBitInfoMap()
    _MORGAN_GENERATOR.GetFingerprint(mol, additionalOutput=info)
    bit_map = info.GetBitInfoMap() or {}

    out: list[dict[str, Any]] = []
    for bit in sorted(bit_map)[:max_bits]:
        entries = bit_map[bit]
        atom_idx, radius = entries[0]
        atom = mol.GetAtomWithIdx(int(atom_idx))
        out.append(
            {
                "bit": int(bit),
                "n_occurrences": len(entries),
                "centre_atom_index": int(atom_idx),
                "centre_atom_symbol": atom.GetSymbol(),
                "centre_is_aromatic": bool(atom.GetIsAromatic()),
                "radius": int(radius),
            }
        )
    return out


# --------------------------------------------------------------------------
# Scaffolds (D7)
# --------------------------------------------------------------------------


def bemis_murcko_scaffold(smiles: str) -> str:
    """Bemis-Murcko scaffold SMILES: ring systems plus their linkers.

    Side chains are removed, so molecules in one analogue series collapse to a
    shared key. That key is what we group on when splitting, which is what
    stops a 4-anilinoquinazoline in the test set from having fifty near-twins
    in the training set.

    Returns ACYCLIC_SCAFFOLD_KEY for molecules with no ring system: RDKit
    yields an empty string for these, and letting each empty string be its own
    group would silently scatter unrelated acyclic compounds across the splits
    while claiming they were scaffold-separated.
    """
    mol = mol_from_smiles(smiles)
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    except Exception as exc:
        raise ValueError(f"scaffold extraction failed for {smiles!r}: {exc}") from exc
    if scaffold is None or scaffold.GetNumAtoms() == 0:
        return config.ACYCLIC_SCAFFOLD_KEY
    scaffold_smiles = Chem.MolToSmiles(scaffold, isomericSmiles=False, canonical=True)
    return scaffold_smiles or config.ACYCLIC_SCAFFOLD_KEY


def generic_scaffold(smiles: str) -> str:
    """Scaffold with all atoms made carbon and all bonds single.

    A coarser grouping, reported for context: it reveals that quinazolines and
    pyrimidines that look different by exact scaffold share one topology.
    """
    mol = mol_from_smiles(smiles)
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    if scaffold is None or scaffold.GetNumAtoms() == 0:
        return config.ACYCLIC_SCAFFOLD_KEY
    try:
        generic = MurckoScaffold.MakeScaffoldGeneric(scaffold)
    except Exception:
        return Chem.MolToSmiles(scaffold, isomericSmiles=False)
    return Chem.MolToSmiles(generic, isomericSmiles=False, canonical=True) or config.ACYCLIC_SCAFFOLD_KEY


@dataclass
class ScaffoldAssignment:
    smiles: str
    scaffold: str
    generic_scaffold: str
    is_acyclic: bool


def assign_scaffolds(smiles_list: Iterable[str]) -> list[ScaffoldAssignment]:
    out: list[ScaffoldAssignment] = []
    for smiles in smiles_list:
        scaffold = bemis_murcko_scaffold(smiles)
        out.append(
            ScaffoldAssignment(
                smiles=smiles,
                scaffold=scaffold,
                generic_scaffold=generic_scaffold(smiles),
                is_acyclic=scaffold == config.ACYCLIC_SCAFFOLD_KEY,
            )
        )
    return out


# --------------------------------------------------------------------------
# Similarity
# --------------------------------------------------------------------------


def tanimoto(fp_a: Any, fp_b: Any) -> float:
    return float(DataStructs.TanimotoSimilarity(fp_a, fp_b))


def bulk_tanimoto(query_fp: Any, reference_fps: Sequence[Any]) -> np.ndarray:
    """Similarity of one query against a reference library.

    Uses RDKit's bulk routine, which is a C++ loop over bitset popcounts and
    orders of magnitude faster than a Python loop.
    """
    if not reference_fps:
        return np.zeros((0,), dtype=np.float64)
    return np.asarray(
        DataStructs.BulkTanimotoSimilarity(query_fp, list(reference_fps)),
        dtype=np.float64,
    )
