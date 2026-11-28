"""Match an extracted spectrum to a reference spectrum.

Two stages. First a cheap scatter-add over the flattened library gives a
shortlist of spectra that share peaks with the query. Then each shortlisted
spectrum is scored properly with a greedy one-to-one cosine, which is the
standard way to compare fragmentation spectra and does not reward a library
spectrum for having a forest of peaks near one of ours.

The m/z we read off a picture is not uniformly precise: peaks whose value
was printed are exact, the rest come from the axis calibration. The
tolerance below is set for the calibrated ones.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .library import Library
from .spectra import Spectrum


PRECURSOR_BONUS = 0.05
FORMULA_FLOOR = 0.35  # a formula-matching hit this weak is not evidence


@dataclass
class Hit:
    index: int
    score: float
    shared: int
    smiles: str
    inchikey: str
    name: str
    precursor: float


def _shortlist(lib: Library, mz: np.ndarray, inten: np.ndarray, tol: float, top: int):
    scores = np.zeros(len(lib), dtype=np.float32)
    for m, w in zip(mz, inten):
        lo = np.searchsorted(lib.peak_mz, m - tol, side="left")
        hi = np.searchsorted(lib.peak_mz, m + tol, side="right")
        if hi <= lo:
            continue
        np.add.at(scores, lib.peak_owner[lo:hi], w * lib.peak_intensity[lo:hi])
    if not scores.any():
        return np.zeros(0, dtype=int), scores
    k = min(top, len(scores))
    idx = np.argpartition(-scores, k - 1)[:k]
    return idx[np.argsort(-scores[idx])], scores


def greedy_cosine(
    q_mz: np.ndarray,
    q_in: np.ndarray,
    r_mz: np.ndarray,
    r_in: np.ndarray,
    tol: float,
) -> tuple[float, int]:
    """Cosine over a one-to-one peak assignment, best pairs claimed first."""
    if len(q_mz) == 0 or len(r_mz) == 0:
        return 0.0, 0
    pairs = []
    for i, (m, w) in enumerate(zip(q_mz, q_in)):
        lo = np.searchsorted(r_mz, m - tol, side="left")
        hi = np.searchsorted(r_mz, m + tol, side="right")
        for j in range(lo, hi):
            pairs.append((w * r_in[j], i, j))
    if not pairs:
        return 0.0, 0
    pairs.sort(reverse=True)
    used_q: set[int] = set()
    used_r: set[int] = set()
    dot = 0.0
    shared = 0
    for value, i, j in pairs:
        if i in used_q or j in used_r:
            continue
        used_q.add(i)
        used_r.add(j)
        dot += float(value)
        shared += 1
    denom = float(np.linalg.norm(q_in) * np.linalg.norm(r_in))
    return (dot / denom if denom else 0.0), shared


def search(
    lib: Library,
    spectrum: Spectrum,
    tol: float = 0.35,
    precursor_tol: float = 0.05,
    shortlist: int = 300,
    top: int = 5,
    formula: str | None = None,
) -> list[Hit]:
    s = spectrum.normalised()
    if len(s.mz) == 0:
        return []
    order = np.argsort(s.mz)
    q_mz = s.mz[order].astype(np.float32)
    q_in = s.intensity[order].astype(np.float32)

    idx, scores = _shortlist(lib, q_mz, q_in, tol, shortlist)
    if formula:
        # The figure printed the molecular formula, so the answer is one of
        # the library entries that has it. Score all of those, not just the
        # ones that happened to reach the shared-peak shortlist.
        same = lib.by_formula(formula)
        if len(same):
            idx = np.unique(np.concatenate([idx, same]))
    if len(idx) == 0:
        return []

    precursor = spectrum.precursor
    polarity = spectrum.polarity
    # Where the figure printed no precursor, the heaviest peak we read is
    # usually the surviving precursor ion. That is too weak to filter on,
    # but strong enough to break ties: two compounds can share their small
    # fragments and differ only in the parent they came from.
    implied = float(q_mz[-1]) if len(q_mz) else None

    hits: list[Hit] = []
    for i in idx:
        i = int(i)
        if precursor is not None and np.isfinite(lib.precursor[i]):
            if abs(float(lib.precursor[i]) - precursor) > precursor_tol:
                continue
        if polarity is not None:
            if bool(lib.positive[i]) != polarity.startswith("pos"):
                continue
        r_mz, r_in = lib.peaks(i)
        score, shared = greedy_cosine(q_mz, q_in, r_mz, r_in, tol)
        if (
            precursor is None
            and implied is not None
            and np.isfinite(lib.precursor[i])
            and abs(float(lib.precursor[i]) - implied) <= 0.4
        ):
            score = min(1.0, score + PRECURSOR_BONUS)
        hits.append(
            Hit(
                index=i,
                score=score,
                shared=shared,
                smiles=lib.smiles[i],
                inchikey=lib.inchikey[i],
                name=lib.name[i],
                precursor=float(lib.precursor[i]),
            )
        )
    hits.sort(key=lambda h: (-h.score, -h.shared))
    if formula:
        # A printed formula is hard evidence, so an entry that agrees with it
        # goes first — unless none of them explains the peaks at all, which
        # usually means we misread the formula rather than the spectrum.
        agree = [h for h in hits if lib.formula[h.index] == formula]
        if agree and agree[0].score >= FORMULA_FLOOR:
            rest = [h for h in hits if lib.formula[h.index] != formula]
            hits = agree + rest
    return hits[:top]
