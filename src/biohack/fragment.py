"""In-silico fragmentation, for the spectra with no entry in the library.

When a spectrum matches nothing in `ms_database`, its molecule has to come
from `candidates`, which gives structures and no spectra at all. So we
predict the spectrum instead: break the molecule along its bonds the way a
collision cell would, and ask which candidate explains the peaks we read.

This is deliberately a simple combinatorial fragmenter in the MAGMa/MetFrag
spirit rather than a learned model: break up to `max_breaks` bonds, keep
every connected piece, and allow the hydrogen transfers that fragmentation
actually makes. It needs no training data and no network.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Descriptors import ExactMolWt

RDLogger.DisableLog("rdApp.*")

PROTON = 1.0072765
ELECTRON = 0.00054858
HYDROGEN = 1.0078250319

# adduct -> mass added to the neutral molecule to give the observed ion
ADDUCTS_POSITIVE = {
    "[M+H]+": PROTON,
    # A protonated molecule that loses water in the source is common enough
    # that leaving it out excludes the right structure outright whenever a
    # figure quotes the water-loss ion as its precursor.
    "[M+H-H2O]+": PROTON - 18.010565,
    "[M+H-2H2O]+": PROTON - 2 * 18.010565,
    "[M+Na]+": 22.989218 - ELECTRON,
    "[M+NH4]+": 18.033823 - ELECTRON,
    "[M+K]+": 38.963158 - ELECTRON,
    "[M+H-NH3]+": PROTON - 17.026549,
    "[M]+": -ELECTRON,
}
ADDUCTS_NEGATIVE = {
    "[M-H]-": -PROTON,
    "[M+CH3COOH-H]-": 59.013305,
    "[M+Cl]-": 34.969402 + ELECTRON,
    "[M+HCOOH-H]-": 44.997654,
    "[M-H2O-H]-": -PROTON - 18.010565,
    "[M]-": ELECTRON,
}


@dataclass
class Prediction:
    score: float
    explained: int
    adduct: str


@lru_cache(maxsize=4096)
def _mol(smiles: str):
    m = Chem.MolFromSmiles(smiles)
    return m


def exact_mass(smiles: str) -> float | None:
    m = _mol(smiles)
    return float(ExactMolWt(m)) if m is not None else None


def _breakable_bonds(mol) -> list[int]:
    out = []
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE:
            continue
        if b.IsInRing():
            continue
        if b.GetBeginAtom().GetAtomicNum() == 1 or b.GetEndAtom().GetAtomicNum() == 1:
            continue
        out.append(b.GetIdx())
    return out


@lru_cache(maxsize=2048)
def fragment_masses(smiles: str, max_breaks: int = 2) -> tuple[float, ...]:
    """Neutral masses of every connected piece reachable by breaking up to
    `max_breaks` acyclic single bonds."""
    mol = _mol(smiles)
    if mol is None:
        return ()
    mol = Chem.AddHs(mol)
    bonds = _breakable_bonds(mol)
    masses: set[float] = set()
    masses.add(round(float(ExactMolWt(mol)), 4))
    if not bonds:
        return tuple(sorted(masses))
    bonds = bonds[:40]  # keep the combinatorics sane on big molecules
    for k in range(1, max_breaks + 1):
        for combo in combinations(bonds, k):
            try:
                pieces = Chem.FragmentOnBonds(mol, list(combo), addDummies=False)
                frags = Chem.GetMolFrags(pieces, asMols=True, sanitizeFrags=False)
            except Exception:
                continue
            for f in frags:
                try:
                    masses.add(round(float(ExactMolWt(f)), 4))
                except Exception:
                    continue
    return tuple(sorted(masses))


def predicted_ions(
    smiles: str, polarity: str, max_breaks: int = 2, h_shifts: tuple[int, ...] = (-1, 0, 1)
) -> np.ndarray:
    """Observable fragment ion m/z for a structure, with hydrogen transfers."""
    base = fragment_masses(smiles, max_breaks)
    if not base:
        return np.zeros(0)
    charge = PROTON if polarity != "negative" else -PROTON
    out = set()
    for m in base:
        for h in h_shifts:
            out.add(round(m + h * HYDROGEN + charge, 4))
    return np.array(sorted(out))


def score_candidate(
    smiles: str,
    mz: np.ndarray,
    intensity: np.ndarray,
    polarity: str,
    tol: float = 0.35,
    max_breaks: int = 2,
) -> Prediction:
    """Fraction of the query's intensity explained by predicted fragments."""
    ions = predicted_ions(smiles, polarity, max_breaks)
    if len(ions) == 0 or len(mz) == 0:
        return Prediction(0.0, 0, "")
    total = float(intensity.sum()) or 1.0
    explained = 0
    hit = 0.0
    for m, w in zip(mz, intensity):
        j = np.searchsorted(ions, m)
        near = ions[max(0, j - 1) : j + 1]
        if len(near) and float(np.min(np.abs(near - m))) <= tol:
            explained += 1
            hit += float(w)
    return Prediction(score=hit / total, explained=explained, adduct="")


def adduct_options(polarity: str | None) -> dict[str, float]:
    if polarity == "negative":
        return ADDUCTS_NEGATIVE
    if polarity == "positive":
        return ADDUCTS_POSITIVE
    return {**ADDUCTS_POSITIVE, **ADDUCTS_NEGATIVE}


def precursor_candidates(
    precursor: float, polarity: str | None, masses: np.ndarray, tol: float = 0.02
) -> dict[str, np.ndarray]:
    """Which candidate structures could give this precursor, by adduct."""
    out: dict[str, np.ndarray] = {}
    for name, delta in adduct_options(polarity).items():
        want = precursor - delta
        idx = np.flatnonzero(np.abs(masses - want) <= tol)
        if len(idx):
            out[name] = idx
    return out
