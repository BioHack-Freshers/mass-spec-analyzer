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


# Nothing we read off a picture is allowed to *exclude* a library entry.
# Every header field here was recovered by our own character recogniser from
# twelve-pixel text, and a field we misread would otherwise throw the right
# answer away silently: filtering on a precursor at 0.05 when our own
# measured axis error is 0.15 at the median does exactly that. So the header
# ranks candidates instead of eliminating them -- it pushes agreement up and
# disagreement down, and the fragmentation pattern still decides.
PRECURSOR_BONUS = 0.05        # agrees loosely with a precursor we worked out
EXACT_PRECURSOR_BONUS = 0.20  # agrees to four decimals with one we worked out
PRINTED_PRECURSOR_BONUS = 0.15  # agrees with one the figure printed
# Our own measured axis error is 0.15 m/z at the median. A precursor we took
# from the heaviest labelled peak that nevertheless agrees with a library
# entry's own precursor to within 0.02 is therefore not a coincidence: it is
# the same parent ion, printed by the figure as a label and recorded by the
# library as a precursor. On the worked example this is what separates
# naringenin (parent 271.0612, ours 271.0612) from a trisaccharide whose
# parent is 625.18 and whose cosine is higher, and theobromine (181.0720,
# ours 181.0720) from a pyrrolidine at 181.0600.
EXACT_PRECURSOR_TOL = 0.02
POLARITY_BONUS = 0.10         # agrees with the printed polarity
POLARITY_PENALTY = 0.10       # contradicts it
FORMULA_FLOOR = 0.35  # a formula-matching hit this weak is not evidence

# An intensity-weighted cosine is the standard comparison and it is the
# right one, but it has a blind spot: a spectrum whose base peak carries
# almost all the intensity scores 0.97 against anything that shares that one
# peak, and the weak peaks that actually distinguish two candidates count for
# almost nothing. Real pile spectrum 0001 is the case in point -- four peaks,
# three of them under 1% -- where exactly one library entry out of 156,514
# explains all four masses to within 0.002, and it did not reach the top
# eight by cosine. So how many of the query's peaks an entry explains *at
# all*, at a tolerance tight enough that agreement is not a coincidence, is
# scored alongside the cosine. It ranks; it never excludes.
TIGHT_TOL = 0.01      # a printed label is exact to four decimals
# our own measured reading error at the ninetieth percentile, used only for
# entries whose formula the figure printed
FORMULA_TOL = 0.8
COVERAGE_BONUS = 0.5  # full marks for explaining every peak precisely
COVERAGE_SHORTLIST = 150
PRINTED_MASS_TOL = 0.02   # a precursor the figure printed is exact
PRECURSOR_SHORTLIST = 400  # how many same-parent entries to score at most


@dataclass
class Hit:
    index: int
    score: float  # cosine plus the header agreement bonuses, used to rank
    shared: int
    smiles: str
    inchikey: str
    name: str
    precursor: float
    cosine: float = 0.0  # the fragmentation match on its own, for reporting
    tight: int = 0       # query peaks explained within TIGHT_TOL, one-to-one
    coverage: float = 0.0  # ... as a fraction of the query's peaks
    mass_error: float = 0.0  # mean |delta m| over those peaks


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


def _coverage_shortlist(lib: Library, mz: np.ndarray, tol: float, top: int):
    """Entries ranked by how many of the query's peaks they explain at all.

    Deliberately unweighted: one count per query peak, so a 0.2% peak is
    worth exactly as much as the base peak. This is the channel that finds
    the entry explaining every weak diagnostic peak, which the
    intensity-weighted shortlist cannot see.
    """
    counts = np.zeros(len(lib), dtype=np.int32)
    for m in mz:
        lo = np.searchsorted(lib.peak_mz, m - tol, side="left")
        hi = np.searchsorted(lib.peak_mz, m + tol, side="right")
        if hi <= lo:
            continue
        counts[np.unique(lib.peak_owner[lo:hi])] += 1
    if not counts.any():
        return np.zeros(0, dtype=int)
    k = min(top, len(counts))
    idx = np.argpartition(-counts, k - 1)[:k]
    idx = idx[counts[idx] >= 2]  # one shared peak is not evidence of anything
    return idx[np.argsort(-counts[idx])]


def tight_agreement(
    q_mz: np.ndarray, r_mz: np.ndarray, tol: float = TIGHT_TOL
) -> tuple[int, float]:
    """How many query peaks a reference explains one-to-one, and how closely."""
    if len(q_mz) == 0 or len(r_mz) == 0:
        return 0, 0.0
    pairs = []
    for i, m in enumerate(q_mz):
        lo = np.searchsorted(r_mz, m - tol, side="left")
        hi = np.searchsorted(r_mz, m + tol, side="right")
        for j in range(lo, hi):
            pairs.append((abs(float(r_mz[j]) - float(m)), i, j))
    if not pairs:
        return 0, 0.0
    pairs.sort()
    used_q: set[int] = set()
    used_r: set[int] = set()
    errors = []
    for err, i, j in pairs:
        if i in used_q or j in used_r:
            continue
        used_q.add(i)
        used_r.add(j)
        errors.append(err)
    return len(errors), float(np.mean(errors)) if errors else 0.0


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


def scores_for(lib: Library, idx: np.ndarray, q_mz: np.ndarray, tol: float) -> np.ndarray:
    """How many of the query's peaks each of these entries carries. Used only
    to decide which same-parent entries are worth scoring when there are more
    of them than we are willing to score."""
    out = np.zeros(len(idx), dtype=np.int32)
    for n, i in enumerate(idx):
        r_mz, _r_in = lib.peaks(int(i))
        if len(r_mz) == 0:
            continue
        pos = np.searchsorted(r_mz, q_mz)
        left = np.clip(pos - 1, 0, len(r_mz) - 1)
        right = np.clip(pos, 0, len(r_mz) - 1)
        near = np.minimum(np.abs(r_mz[left] - q_mz), np.abs(r_mz[right] - q_mz))
        out[n] = int(np.sum(near <= tol))
    return out


def search(
    lib: Library,
    spectrum: Spectrum,
    tol: float = 0.35,
    precursor_tol: float = 0.05,
    shortlist: int = 300,
    top: int = 5,
    formula: str | None = None,
    precursor_printed: bool = True,
    precise: bool = False,
) -> list[Hit]:
    """Find the library entries that best explain this spectrum.

    Scoring 156,514 reference spectra one at a time would be far too slow, so
    the library is held as one long array of peaks sorted by m/z. Each query
    peak becomes two `searchsorted` calls to find the slice of library peaks
    within tolerance, and one scatter-add to credit the entries they belong
    to. That gives every entry a shared-peak score in about twenty
    milliseconds, and the shortlist comes off the top of it.

    The shortlist is then rescored properly with a greedy one-to-one cosine,
    where each query peak may be spent on at most one library peak. Without
    that constraint a dense reference spectrum scores well against anything
    simply by having a peak near everything.

    Candidates reach the shortlist through up to three doors, because the
    shared-peak score alone misses entries it should not. A printed molecular
    formula pulls in entries of that composition, and a printed precursor
    pulls in entries at that mass — on the spectra that print a precursor the
    library holds an entry at that mass 90 times out of 107, while the
    shared-peak shortlist contains a consistent one only 68 times. Entries let
    in this way still have to earn their rank on the fragmentation: these
    channels add candidates, they never promote them.
    """
    s = spectrum.normalised()
    if len(s.mz) == 0:
        return []
    order = np.argsort(s.mz)
    q_mz = s.mz[order].astype(np.float32)
    q_in = s.intensity[order].astype(np.float32)

    formula_set: set[int] = set()
    idx, scores = _shortlist(lib, q_mz, q_in, tol, shortlist)
    if precise:
        # a second, unweighted channel: entries that explain the query's
        # weak peaks as well as its tall ones
        cov = _coverage_shortlist(lib, q_mz, TIGHT_TOL, COVERAGE_SHORTLIST)
        if len(cov):
            idx = np.unique(np.concatenate([idx, cov])) if len(idx) else cov
    # A third channel, on the parent ion the figure printed. The formula
    # channel exists because a printed formula points at library entries the
    # shared-peak shortlist never reaches; a printed precursor does the same,
    # and on the printed-precursor spectra the library holds an entry at that
    # mass 90 times out of 107 while the shortlist contains a consistent one
    # only 68 times. Entries pulled in this way still have to earn their place
    # on the fragmentation: this adds candidates, it never promotes them.
    precursor_set: set[int] = set()
    if precursor_printed and spectrum.precursor:
        near = np.flatnonzero(
            np.abs(lib.precursor - float(spectrum.precursor)) <= PRINTED_MASS_TOL
        )
        if len(near):
            if len(near) > PRECURSOR_SHORTLIST:
                # keep the ones that share any peak with us, then fill
                order_by_overlap = near[np.argsort(-scores_for(lib, near, q_mz, tol))]
                near = order_by_overlap[:PRECURSOR_SHORTLIST]
            precursor_set = set(int(i) for i in near)
            idx = np.unique(np.concatenate([idx, near])) if len(idx) else near
    if formula:
        # The figure printed the molecular formula, so the answer is one of
        # the library entries that has it. Score all of those, not just the
        # ones that happened to reach the shared-peak shortlist.
        same = lib.by_formula(formula)
        if len(same):
            idx = np.unique(np.concatenate([idx, same]))
            formula_set = set(int(i) for i in same)
    if len(idx) == 0:
        return []

    polarity = spectrum.polarity
    # A precursor the figure *printed* is exact, and filtering the library to
    # that mass is the strongest single constraint available. A precursor we
    # worked out from the heaviest peak is not: it carries the axis's own
    # error, which is a tenth of a mass unit at the median and most of a unit
    # at the ninetieth percentile, so filtering on it at 0.05 throws the right
    # answer away far more often than it removes a wrong one. It is still
    # strong enough to break ties between compounds that share their small
    # fragments and differ only in the parent they came from.
    precursor = spectrum.precursor if precursor_printed else None
    implied = spectrum.precursor if not precursor_printed else None
    if implied is None:
        implied = float(q_mz[-1]) if len(q_mz) else None

    hits: list[Hit] = []
    for i in idx:
        i = int(i)
        r_mz, r_in = lib.peaks(i)
        # Where the figure printed the formula, the formula is the hard
        # evidence and our own masses are the soft part: the axis error we
        # measured on this dataset is 0.15 m/z at the median and 0.79 at the
        # ninetieth percentile. Judging a formula-matching entry at a
        # tolerance tighter than our own error throws it away for being
        # read imprecisely, which is how spectrum 0002 lost a ceramide whose
        # printed formula we had read correctly.
        peak_tol = FORMULA_TOL if i in formula_set else tol
        cosine, shared = greedy_cosine(q_mz, q_in, r_mz, r_in, peak_tol)
        score = cosine
        tight, mass_error = (0, 0.0)
        coverage = 0.0
        if precise:
            tight, mass_error = tight_agreement(q_mz, r_mz)
            coverage = tight / len(q_mz)
            # Full marks only for explaining every peak, and only once at
            # least three peaks are involved: two peaks agreeing is a
            # coincidence a library of 156,514 entries will supply.
            if tight >= 3:
                score += COVERAGE_BONUS * coverage
            elif tight >= 2:
                score += 0.25 * COVERAGE_BONUS * coverage
        lib_prec = float(lib.precursor[i]) if np.isfinite(lib.precursor[i]) else None
        if lib_prec is not None and precursor is not None:
            if abs(lib_prec - precursor) <= precursor_tol:
                score += PRINTED_PRECURSOR_BONUS
        elif lib_prec is not None and implied is not None:
            gap = abs(lib_prec - implied)
            if gap <= EXACT_PRECURSOR_TOL:
                score += EXACT_PRECURSOR_BONUS
            elif gap <= 0.4:
                score += PRECURSOR_BONUS
        if polarity is not None:
            agrees = bool(lib.positive[i]) == polarity.startswith("pos")
            score += POLARITY_BONUS if agrees else -POLARITY_PENALTY
        # No upper clamp: a base-peak-dominated cosine already sits at 1.0
        # against half the shortlist, and a ceiling there would throw away
        # exactly the discrimination the coverage term is for. `cosine` is
        # carried separately and is what gets reported.
        score = float(max(0.0, score))
        hits.append(
            Hit(
                index=i,
                score=score,
                cosine=float(cosine),
                shared=shared,
                smiles=lib.smiles[i],
                inchikey=lib.inchikey[i],
                name=lib.name[i],
                precursor=float(lib.precursor[i]),
                tight=int(tight),
                coverage=float(coverage),
                mass_error=float(mass_error),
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
