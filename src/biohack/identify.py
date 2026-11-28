"""Give each spectrum a structure.

Two routes, in order of evidence:

1. The reference library. If a library spectrum fragments the same way, we
   take its structure. This is the strongest evidence available and covers
   most of the pile.
2. The candidate list. The brief says some compounds "only match to
   molecules we have no spectra for", so for anything the library cannot
   explain we fall back to predicting spectra for the candidate structures
   and keeping the one that accounts for what we actually saw.

Everything else is left blank. A wrong structure and a blank score the
same, but a blank is honest and keeps the report readable.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

from . import fragment, match
from .library import Library
from .spectra import Spectrum

RDLogger.DisableLog("rdApp.*")

LIBRARY_ACCEPT = 0.60  # cosine below this is not a call
FORMULA_BACKED_ACCEPT = 0.40  # ... unless the printed formula agrees with it
CANDIDATE_ACCEPT = 0.35  # fraction of intensity a candidate must explain


@dataclass
class Call:
    spectrum_id: str
    smiles: str = ""
    inchikey14: str = ""
    source: str = ""  # "library" | "candidate" | ""
    score: float = 0.0
    name: str = ""
    adduct: str = ""
    n_peaks: int = 0
    precursor: float | None = None
    # The best library match when it was too weak to call. Kept so the
    # blanks can be reviewed as a group rather than silently discarded.
    runner_up_smiles: str = ""
    runner_up_inchikey14: str = ""
    runner_up_score: float = 0.0


def molecular_formula(smiles: str) -> str:
    """Hill-notation formula for a SMILES, with any charge marker dropped."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return ""
    try:
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula

        return CalcMolFormula(mol).rstrip("+-").replace("+", "").replace("-", "")
    except Exception:
        return ""


def inchikey14(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return ""
    try:
        return Chem.MolToInchiKey(mol)[:14]
    except Exception:
        return ""


@dataclass
class Candidates:
    ids: list[str]
    smiles: list[str]
    masses: np.ndarray


def load_candidates(path: str | Path) -> Candidates:
    ids: list[str] = []
    smiles: list[str] = []
    masses: list[float] = []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            smi = row.get("smiles", "").strip()
            m = fragment.exact_mass(smi)
            if m is None:
                continue
            ids.append(row.get("candidate_id", "").strip())
            smiles.append(smi)
            masses.append(m)
    return Candidates(ids=ids, smiles=smiles, masses=np.array(masses))


def call_spectrum(
    spectrum: Spectrum,
    lib: Library,
    candidates: Candidates,
    tol: float = 0.35,
    library_accept: float = LIBRARY_ACCEPT,
    candidate_accept: float = CANDIDATE_ACCEPT,
    candidate_cap: int = 0,  # 0 = score every candidate
) -> Call:
    call = Call(
        spectrum_id=spectrum.title,
        n_peaks=len(spectrum.mz),
        precursor=spectrum.precursor,
    )
    if len(spectrum.mz) == 0:
        return call

    printed_formula = (spectrum.meta.get("FORMULA") or "").strip()
    hits = match.search(
        lib,
        spectrum,
        tol=tol,
        top=25 if printed_formula else 5,
        formula=printed_formula or None,
    )
    if printed_formula:
        # The figure told us the molecular formula. A match that disagrees
        # with it is wrong however well the peaks line up, so prefer the
        # best hit that agrees and only fall back if none does.
        agree = [h for h in hits if lib.formula[h.index] == printed_formula]
        if agree:
            hits = agree + [h for h in hits if h not in agree]
    formula_backed = bool(
        hits and printed_formula and lib.formula[hits[0].index] == printed_formula
    )
    accept = FORMULA_BACKED_ACCEPT if formula_backed else library_accept
    if hits and hits[0].score >= accept:
        best = hits[0]
        call.smiles = best.smiles
        call.inchikey14 = (best.inchikey or inchikey14(best.smiles))[:14]
        call.source = "library"
        call.score = round(best.score, 4)
        call.name = best.name
        call.source = "library+formula" if formula_backed else "library"
        return call

    # no library spectrum explains it: predict spectra for the candidates
    s = spectrum.normalised()
    polarity = spectrum.polarity or "positive"
    shortlist: list[int] = []
    adduct_of: dict[int, str] = {}
    constrained = False

    def collect(precursor_mz: float, tol: float) -> None:
        by_adduct = fragment.precursor_candidates(
            precursor_mz, spectrum.polarity, candidates.masses, tol=tol
        )
        for name, idx in by_adduct.items():
            for i in idx:
                shortlist.append(int(i))
                adduct_of.setdefault(int(i), name)

    if spectrum.precursor is not None:
        collect(spectrum.precursor, 0.02)
    else:
        # Most figures print no precursor, but the heaviest peak we read is
        # usually the surviving precursor ion, and a mass window around it
        # is a far better filter than trying every candidate in turn.
        collect(float(s.mz.max()), 0.4)
    constrained = bool(shortlist)
    if not shortlist:
        n = candidate_cap or len(candidates.ids)
        shortlist = list(range(min(len(candidates.ids), n)))

    if printed_formula:
        narrowed = [
            i for i in shortlist
            if molecular_formula(candidates.smiles[i]) == printed_formula
        ]
        if narrowed:
            shortlist = narrowed
            constrained = True
        elif not any(
            molecular_formula(sm) == printed_formula for sm in candidates.smiles
        ):
            # the figure printed a formula no candidate structure has, so the
            # answer is not in the candidate list at all
            if hits:
                _record_runner_up(call, hits[0])
            return call

    best_i, best_pred = -1, None
    for i in shortlist:
        pred = fragment.score_candidate(
            candidates.smiles[i], s.mz, s.intensity, polarity, tol=tol
        )
        if best_pred is None or pred.score > best_pred.score:
            best_i, best_pred = i, pred

    # An unconstrained search tries every structure in the list, so it finds
    # a decent-looking explanation by chance far more easily than a search
    # confined to the right mass. Ask more of it.
    need = candidate_accept if constrained else max(candidate_accept, 0.55)
    if best_pred is not None and best_pred.score >= need:
        call.smiles = candidates.smiles[best_i]
        call.inchikey14 = inchikey14(call.smiles)
        call.source = "candidate"
        call.score = round(best_pred.score, 4)
        call.name = candidates.ids[best_i]
        call.adduct = adduct_of.get(best_i, "")
        call.source = "candidate" if constrained else "candidate-unconstrained"
    elif hits:
        # keep the library's best guess on record even when it is too weak
        _record_runner_up(call, hits[0])
    return call


def _record_runner_up(call: Call, hit) -> None:
    call.score = round(hit.score, 4)
    call.name = hit.name
    call.runner_up_smiles = hit.smiles
    call.runner_up_inchikey14 = (hit.inchikey or inchikey14(hit.smiles))[:14]
    call.runner_up_score = round(hit.score, 4)


def write_structures(path: str | Path, calls: list[Call]) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["spectrum_id", "smiles", "inchikey14"])
        for c in calls:
            w.writerow([c.spectrum_id, c.smiles, c.inchikey14])


def write_report(path: str | Path, calls: list[Call]) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps([asdict(c) for c in calls], indent=1))
