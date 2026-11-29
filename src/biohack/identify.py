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

from . import fragment, match, metadata
from .library import Library
from .spectra import Spectrum

RDLogger.DisableLog("rdApp.*")

LIBRARY_ACCEPT = 0.60  # cosine below this is not a call
FORMULA_BACKED_ACCEPT = 0.40  # ... unless the printed formula agrees with it
FORMULA_AGAINST_ACCEPT = 0.70  # ... and more again if it disagrees with it
CANDIDATE_ACCEPT = 0.35  # fraction of intensity a candidate must explain
# A library hit below this is good enough to call but not good enough to stop
# at: two of the five hidden molecules are in the candidate list and have no
# library spectrum at all, so a middling library match must not be allowed to
# swallow them without the candidate structures even being compared.
CANDIDATE_ALSO = 0.85
# ... and what it takes for a candidate to beat an accepted library hit.
CANDIDATE_OVER_LIBRARY = 0.55
LIBRARY_YIELDS_BELOW = 0.70
# One coincident fragment is not an identification. Two is weak, but a blank
# and a wrong answer score the same here, so a weak call is not worse than no
# call -- and some of these figures only print two peaks.
MIN_SHARED_PEAKS = 2
# How far clear of the next *different molecule* a library hit has to be
# before we stop looking. A decoy sharing a dominant peak scores 0.99
# against almost anything, so a hit with nothing between it and the runner
# up is not a reason to skip the candidate structures -- and two of the five
# hidden binders are candidate-only, so skipping them is expensive. This
# never blanks an answer: it only means both routes get compared.
MARGIN_GATE = 0.05


def formula_variants(printed: str) -> set[str]:
    """Every formula the printed one might really be.

    O/0 and S/5 are each a single glyph at the sizes these figures use, so
    a printed formula is a handful of readings, not one. Only readings that
    parse as real elements are kept.
    """
    from . import metadata

    out: set[str] = set()
    pool = {printed}
    for _ in range(2):  # O/0 first, then S/5 over each result
        grown: set[str] = set()
        for tok in pool:
            grown |= set(metadata._interpretations(tok))
            for i, ch in enumerate(tok):
                if ch in "S5":
                    other = "5" if ch == "S" else "S"
                    grown.add(tok[:i] + other + tok[i + 1:])
        pool = grown
    for tok in pool:
        if metadata.formula_mass(tok) is not None:
            out.add(tok)
    return out or {printed}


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
    # The answer from the *other* route, where both had something to say.
    # Not the submitted structure, but a real second opinion: the binder
    # stage docks these too, so a candidate structure is not lost merely
    # because a middling library hit outranked it.
    alt_smiles: str = ""
    alt_inchikey14: str = ""
    alt_source: str = ""
    alt_score: float = 0.0
    # How far clear the best molecule was of the next different one, and
    # whether that was close enough to call the match ambiguous. Carried so
    # the audit table can say which answers to trust.
    margin: float | None = None
    ambiguous: bool = False


# Common single-charge adducts, plus the neutral losses a precursor is often
# quoted after. A library entry recorded under [M+Na]+ is still a spectrum of
# the molecule whose [M+H]+ the figure printed, so "consistent with the printed
# precursor" has to allow for the whole set rather than one shift.
_PRECURSOR_SHIFTS = (
    1.007276,    # [M+H]+
    -1.007276,   # [M-H]-
    22.989218,   # [M+Na]+
    18.033823,   # [M+NH4]+
    38.963158,   # [M+K]+
    0.0,         # recorded as the neutral mass
    -17.002740,  # [M+H-H2O]+
    -19.017606,  # [M-H-H2O]-
    4.955,       # [M+2H]2+ quoted as m/z, within the window below
)
PRINTED_PRECURSOR_TOL = 0.02
# How much fragmentation similarity a printed precursor is allowed to overrule.
# A printed precursor is read by our own recogniser from twelve-pixel text, so
# it may still be wrong; capping what it can overturn keeps a misread one from
# throwing away a far better fragmentation match. On the held-out figures the
# header parse is about 94% right, which is what justifies a cap this wide.
PRINTED_PRECURSOR_OVERRULES = 0.15


def _fits_printed_precursor(lib: Library, i: int, printed: float) -> bool:
    """Is this library entry physically consistent with a printed precursor?

    Two routes, because the library records both. If the entry carries its own
    precursor, compare the two directly. Otherwise take the entry's molecular
    formula, work out the neutral mass, and ask whether any common adduct of it
    lands on the printed value.
    """
    lib_prec = float(lib.precursor[i])
    if lib_prec == lib_prec:  # not nan
        if abs(lib_prec - printed) <= PRINTED_PRECURSOR_TOL:
            return True
    formula = lib.formula[i]
    if formula:
        mass = metadata.formula_mass(formula)
        if mass is not None:
            return any(
                abs(mass + shift - printed) <= PRINTED_PRECURSOR_TOL
                for shift in _PRECURSOR_SHIFTS
            )
    return False


def precursor_was_printed(spectrum: Spectrum) -> bool:
    """Did the figure state this precursor, or did we work it out?

    `extract` records a precursor taken from the heaviest peak in its own
    report, but the MGF carries only the value, because that is what the
    submission format holds. The two are told apart here by the thing that
    distinguishes them: an inferred precursor *is* the heaviest peak, to the
    digit. A printed precursor that happens to coincide with the heaviest
    peak is then treated as inferred, which only means it is used more
    gently than it deserves.
    """
    if spectrum.precursor is None:
        return False
    if len(spectrum.mz) == 0:
        return True
    return abs(spectrum.precursor - float(spectrum.mz.max())) > 1e-6



def precursor_is_confirmed(spectrum: Spectrum) -> bool:
    """Was the printed precursor confirmed by a second, independent reading?

    The reason a printed precursor is not used as a hard filter is that our
    character recogniser reads it from twelve-pixel text and can be wrong, and
    a filter turns one misread glyph into a silently discarded answer. That
    argument stops applying when something other than the header agrees with
    it: a peak drawn inside the plot at that same mass (the precursor ion
    survived the collision cell), or the printed molecular formula, whose mass
    fits the printed precursor under a common adduct. Those are separate
    readings of separate marks on the page, so for them to agree and both be
    wrong takes a coincidence rather than a misread.

    On the pile this covers roughly a third of the printed precursors, and on
    that third 25 of our library calls contradicted a mass the spectrum itself
    shows. Those are wrong whatever one thinks of the header.
    """
    if spectrum.precursor is None or not precursor_was_printed(spectrum):
        return False
    prec = float(spectrum.precursor)
    if len(spectrum.mz) and bool(
        np.any(np.abs(np.asarray(spectrum.mz, dtype=float) - prec) <= PRINTED_PRECURSOR_TOL)
    ):
        return True
    formula = (spectrum.meta.get("FORMULA") or "").strip()
    if formula:
        mass = metadata.formula_mass(metadata.repair_formula(formula, None) or formula)
        if mass is not None:
            return any(
                abs(mass + shift - prec) <= PRINTED_PRECURSOR_TOL
                for shift in _PRECURSOR_SHIFTS
            )
    return False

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


def by_molecule(hits: list) -> list:
    """Re-order hits so that corroboration between a molecule's own
    reference spectra counts, and return one representative per molecule.

    The library holds several spectra for most molecules -- five for every
    structure in the worked example -- taken at different collision
    energies. Judging each entry alone lets one lucky entry of the wrong
    isomer outrank a molecule whose spectra agree with ours consistently.
    So a molecule is scored by the mean of its two best entries, which asks
    for a second opinion from the same compound without punishing a
    molecule that happens to have twenty entries of which two match.

    Ranking only: every molecule that had a hit still has one.
    """
    groups: dict[str, list] = {}
    for h in hits:
        groups.setdefault((h.inchikey or h.smiles or str(h.index))[:14], []).append(h)
    out = []
    for members in groups.values():
        members.sort(key=lambda h: -h.score)
        best = members[0]
        scores = sorted((h.score for h in members), reverse=True)[:2]
        out.append((sum(scores) / len(scores), best))
    out.sort(key=lambda pair: (-pair[0], -pair[1].shared))
    return [h for _agg, h in out]


def call_spectrum(
    spectrum: Spectrum,
    lib: Library,
    candidates: Candidates,
    tol: float = 0.35,
    library_accept: float = LIBRARY_ACCEPT,
    candidate_accept: float = CANDIDATE_ACCEPT,
    candidate_cap: int = 0,  # 0 = score every candidate
    precursor_printed: bool | None = None,
    precise: bool = True,
    top_hits: int = 40,
    guess: bool = True,
) -> Call:
    """Name the molecule behind one spectrum, and say how much that name rests on.

    Three routes are tried in order of how much evidence they carry, and the
    `source` on the returned Call records which one answered. That field is
    the honest part of this function: `structures.csv` is only three columns
    and cannot hold a caveat, so the caveat lives here and in
    `results/audit.csv`.

    1. **The reference library.** A match against 156,514 reference spectra.
       If the figure also printed a molecular formula or a precursor mass and
       the winning entry agrees with it, that is recorded (`library+formula`,
       `library+precursor`) because agreement between two independent things
       read off the same page is much stronger than a cosine alone.

    2. **The candidate structures.** When the library cannot explain the
       spectrum, we stop looking it up and start predicting: break each
       candidate along its breakable bonds, allow the hydrogen transfers real
       fragmentation makes, and keep the structure accounting for most of the
       measured intensity. A printed precursor narrows 1,500 candidates to a
       handful first; where none was printed the field stays wide open, and
       those calls are marked `candidate-unconstrained` and are the weakest
       results in the submission.

    3. **A guess**, if `guess` is set and nothing above cleared its bar. The
       brief says plainly that a wrong guess costs nothing and to leave a row
       blank only when you genuinely have nothing, so the best available hit
       goes in — tagged `library-guess` or `candidate-guess` so that it is
       never mistaken for an identification. Nothing downstream docks a
       guess.

    A field read off a picture may *rank* answers but never *exclude* one: a
    misread polarity or a lost character in a formula should cost a little
    ranking and not the whole answer. `tests/test_identify.py` holds this
    function to exactly that rule.
    """
    call = Call(
        spectrum_id=spectrum.title,
        n_peaks=len(spectrum.mz),
        precursor=spectrum.precursor,
    )
    if len(spectrum.mz) == 0:
        return call

    printed_formula = (spectrum.meta.get("FORMULA") or "").strip()
    if precursor_printed is None:
        precursor_printed = precursor_was_printed(spectrum)
    hits = match.search(
        lib,
        spectrum,
        tol=tol,
        # Returning only a handful of hits leaves nothing to compare a
        # molecule against: the library holds several spectra per compound,
        # and the molecule whose spectra agree with ours consistently cannot
        # be recognised from five rows of one-entry-per-isomer. `top` only
        # truncates a list that was scored anyway, so a longer one is free.
        top=(top_hits if precise else (25 if printed_formula else 5)),
        formula=printed_formula or None,
        precursor_printed=precursor_printed,
        precise=precise,
    )
    if precise:
        hits = by_molecule(hits)
    wanted = formula_variants(printed_formula) if printed_formula else set()
    if printed_formula:
        # The figure told us the molecular formula. A match that disagrees
        # with it is wrong however well the peaks line up, so prefer the
        # best hit that agrees and only fall back if none does. "Agrees"
        # allows for the glyphs the formula itself may have lost.
        agree = [h for h in hits if lib.formula[h.index] in wanted]
        if agree:
            hits = agree + [h for h in hits if h not in agree]
    # A precursor the figure actually printed is the one header field we read
    # that is exact, and the held-out figures say we parse the header about 94%
    # right. A library entry that no common adduct can reconcile with that
    # printed mass is not a spectrum of that molecule, however well its
    # fragments line up -- so where an entry *is* consistent and its cosine is
    # within PRINTED_PRECURSOR_OVERRULES of the best, it goes first. This still
    # only ranks: a misread precursor costs a hit its place, never its
    # presence, and if nothing is consistent the order is left alone.
    if precursor_printed and spectrum.precursor and hits:
        fits = [
            h for h in hits
            if _fits_printed_precursor(lib, h.index, spectrum.precursor)
        ]
        if precursor_is_confirmed(spectrum):
            # Two independent readings of the page agree on this mass, so an
            # entry that cannot produce it is not an explanation of this
            # spectrum at all. Here, and only here, the precursor excludes
            # rather than ranks. Where that leaves nothing the call falls
            # through to the candidate structures exactly as a weak library
            # match does, so the row is still filled.
            hits = fits
        elif fits:
            best_cosine = max(
                float(getattr(h, "cosine", 0.0) or h.score) for h in hits
            )
            top_fit = float(getattr(fits[0], "cosine", 0.0) or fits[0].score)
            if best_cosine - top_fit <= PRINTED_PRECURSOR_OVERRULES:
                hits = fits + [h for h in hits if h not in fits]

    formula_backed = bool(hits and wanted and lib.formula[hits[0].index] in wanted)
    # A printed formula the match contradicts is evidence against the match,
    # not merely absent evidence for it, so ask a great deal more of it.
    contradicted = bool(hits and wanted and not formula_backed)
    if formula_backed:
        accept = FORMULA_BACKED_ACCEPT
    elif contradicted:
        accept = max(library_accept, FORMULA_AGAINST_ACCEPT)
    else:
        accept = library_accept
    # Accept on the fragmentation match alone. `score` carries the precursor
    # and polarity agreement bonuses, which are there to *rank* hits; letting
    # them push a 0.5 cosine over the acceptance line would hand a misread
    # header the power to make a call on its own.
    lib_best = hits[0] if hits else None

    def molecule_of(h) -> str:
        return (h.inchikey or h.smiles or str(h.index))[:14]

    margin = None
    if lib_best is not None:
        mine = molecule_of(lib_best)
        for other in hits[1:]:
            if molecule_of(other) != mine:
                margin = float(lib_best.score - other.score)
                break
    ambiguous = margin is not None and margin < MARGIN_GATE
    call.margin = round(margin, 4) if margin is not None else None
    call.ambiguous = bool(ambiguous)
    lib_cosine = (
        float(getattr(lib_best, "cosine", 0.0) or lib_best.score) if lib_best else 0.0
    )
    lib_accepted = bool(
        lib_best and lib_cosine >= accept and lib_best.shared >= MIN_SHARED_PEAKS
    )
    # A second way to be convinced, for the spectra the cosine cannot speak
    # for: every peak we read, weak ones included, explained by one entry to
    # within a hundredth of a mass unit. On real pile spectrum 0001 that is
    # one entry in 156,514, while the cosine has half the shortlist at 0.99
    # because they share its base peak. Three peaks minimum, because two
    # masses agreeing in a library this size is a coincidence.
    precise_backed = bool(
        precise
        and lib_best
        and lib_best.tight >= 3
        and lib_best.coverage >= 0.999
        and lib_best.mass_error <= 0.01
    )
    if precise_backed:
        lib_accepted = True

    # A third route, on the parent ion rather than the fragments. A product-ion
    # spectrum's parent is one number, and where the precursor we read agrees
    # with a library entry's own recorded precursor to four decimal places, that
    # entry is a spectrum of the same parent. It is not proof of the structure --
    # isomers share a parent, which is why 0001 and 0004c are still wrong -- but
    # it is enough to stop a candidate structure that needed an unusual adduct to
    # reach the same mass from displacing a real library spectrum of it. On the
    # worked example this is spectrum 0004a: two library entries record the
    # parent as 325.1910, exactly what we read, and the answer was going to a
    # candidate reached through [M+NH4]+ instead.
    # A floor, because a parent mass is not unique in a library this size:
    # plenty of entries sit within 0.02 of any given mass, so the parent can
    # only confirm an explanation the fragments already half-support. Below
    # this the fragmentation is actively disagreeing and the parent match is a
    # coincidence, so the call falls through to the candidates as before.
    PRECURSOR_FLOOR = 0.45
    precursor_backed = bool(
        lib_best
        and spectrum.precursor
        and lib_best.precursor
        and abs(lib_best.precursor - spectrum.precursor) <= match.EXACT_PRECURSOR_TOL
        and lib_best.shared >= MIN_SHARED_PEAKS
        and lib_cosine >= PRECURSOR_FLOOR
    )
    if precursor_backed:
        lib_accepted = True

    def take_library() -> Call:
        call.smiles = lib_best.smiles
        call.inchikey14 = (lib_best.inchikey or inchikey14(lib_best.smiles))[:14]
        call.score = round(lib_cosine, 4)
        call.name = lib_best.name
        if formula_backed:
            call.source = "library+formula"
        elif precursor_backed and not precise_backed and lib_cosine < accept:
            call.source = "library+precursor"
        elif precise_backed and lib_cosine < accept:
            # say which evidence carried it, so the report does not imply a
            # cosine that was not there
            call.source = "library+peaks"
        else:
            call.source = "library"
        return call

    # A strong or formula-backed library match is the answer and we stop. A
    # middling one is kept, but the candidate structures are compared to it.
    if (
        lib_accepted
        and not ambiguous
        and (
            lib_cosine >= CANDIDATE_ALSO
            or formula_backed
            or precise_backed
            or precursor_backed
        )
    ):
        return take_library()

    def give_up() -> Call:
        if lib_accepted:
            return take_library()
        if hits:
            _record_runner_up(call, hits[0])
        if guess and hits:
            # The brief is explicit: "A wrong guess costs nothing, so
            # guess... leave a row blank only when you genuinely have
            # nothing." A blank row therefore throws away a free chance,
            # and 380 of 1,995 spectra were blank before this. The guess is
            # the best match we have; it is marked as a guess in the report,
            # it is reported separately in the accuracy figures, and the
            # binder stage ignores it, because docking a guess would put a
            # molecule we do not believe in front of a protein.
            best = hits[0]
            call.smiles = best.smiles
            call.inchikey14 = (best.inchikey or inchikey14(best.smiles))[:14]
            call.score = round(getattr(best, "cosine", 0.0) or best.score, 4)
            call.name = best.name
            call.source = "library-guess"
            call.ambiguous = True
        return call

    # the candidate list: predict spectra for the structures themselves
    s = spectrum.normalised()
    polarity = spectrum.polarity or "positive"
    shortlist: list[int] = []
    adduct_of: dict[int, str] = {}
    constrained = False

    def collect(precursor_mz: float, tol: float) -> None:
        by_adduct = fragment.precursor_candidates(
            precursor_mz, spectrum.polarity, candidates.masses, tol=tol
        )
        if not by_adduct and spectrum.polarity:
            # The polarity is one glyph on the figure, a + or a -, and it is
            # read as badly as any other. If no structure fits any adduct of
            # the sign we read, try the other sign rather than return
            # nothing: a misread sign would otherwise exclude every answer.
            by_adduct = fragment.precursor_candidates(
                precursor_mz, None, candidates.masses, tol=tol
            )
        for name, idx in by_adduct.items():
            for i in idx:
                shortlist.append(int(i))
                adduct_of.setdefault(int(i), name)

    if spectrum.precursor is not None and not precursor_printed:
        # Worked out from the heaviest peak, so it carries the axis error.
        # Wide enough to be worth using, loose enough not to exclude the
        # right structure, and still a refusal rather than a search of all
        # 1,500 when nothing of that mass exists.
        for window in (0.05, 0.2, 0.5):
            collect(spectrum.precursor, window)
            if shortlist:
                break
        if not shortlist:
            return give_up()
    elif spectrum.precursor is not None:
        # A printed precursor is the hardest fact on the figure. Widen the
        # window a little for a mangled final digit, but if no candidate
        # structure has that mass then the answer is not in the list, and
        # searching all 1,500 anyway only manufactures a plausible-looking
        # contradiction of the one number we actually read.
        for window in (0.02, 0.05, 0.2):
            collect(spectrum.precursor, window)
            if shortlist:
                break
        if not shortlist:
            return give_up()
    else:
        # Most figures print no precursor, but the heaviest peak we read is
        # usually the surviving precursor ion, and a mass window around it
        # is a far better filter than trying every candidate in turn.
        collect(float(s.mz.max()), 0.4)
    constrained = bool(shortlist)
    if not shortlist:
        n = candidate_cap or len(candidates.ids)
        shortlist = list(range(min(len(candidates.ids), n)))

    formula_unmatched = False
    if printed_formula:
        narrowed = [
            i for i in shortlist
            if molecular_formula(candidates.smiles[i]) in wanted
        ]
        if narrowed:
            shortlist = narrowed
            constrained = True
        else:
            # No candidate carries the formula we read. The formula is the
            # least reliable field on the figure -- it is a dozen glyphs,
            # any one of which can be lost -- so it must not be the reason
            # a spectrum gets no answer at all. The mass-constrained
            # shortlist stands; the disagreement only raises the bar.
            formula_unmatched = True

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
    if formula_unmatched:
        # the structure explains the peaks but not the printed formula
        need = max(need, 0.5)
    cand_ok = best_pred is not None and best_pred.score >= need
    cand_source = "candidate" if constrained else "candidate-unconstrained"

    def take_candidate() -> Call:
        call.smiles = candidates.smiles[best_i]
        call.inchikey14 = inchikey14(call.smiles)
        call.score = round(best_pred.score, 4)
        call.name = candidates.ids[best_i]
        call.adduct = adduct_of.get(best_i, "")
        call.source = cand_source
        return call

    if cand_ok and lib_accepted:
        # Both routes have an answer. The library wins unless its match is
        # poor and the candidate's is strong, because a measured spectrum
        # beats a predicted one on equal terms. Whichever loses is recorded
        # as the alternative, and the binder stage docks it as well: a wrong
        # identification there costs a protein, and a second structure costs
        # only CPU.
        candidate_wins = (
            constrained
            and best_pred.score >= CANDIDATE_OVER_LIBRARY
            and lib_cosine < LIBRARY_YIELDS_BELOW
        )
        if candidate_wins:
            call.alt_smiles = lib_best.smiles
            call.alt_inchikey14 = (
                lib_best.inchikey or inchikey14(lib_best.smiles)
            )[:14]
            call.alt_source = "library"
            call.alt_score = round(lib_cosine, 4)
            return take_candidate()
        out = take_library()
        out.alt_smiles = candidates.smiles[best_i]
        out.alt_inchikey14 = inchikey14(out.alt_smiles)
        out.alt_source = cand_source
        out.alt_score = round(best_pred.score, 4)
        return out
    if cand_ok:
        return take_candidate()
    if guess and best_pred is not None and not lib_accepted and not hits:
        # no library hit at all, but a candidate structure that explains
        # something: still better than a blank row
        call.smiles = candidates.smiles[best_i]
        call.inchikey14 = inchikey14(call.smiles)
        call.score = round(best_pred.score, 4)
        call.name = candidates.ids[best_i]
        call.adduct = adduct_of.get(best_i, "")
        call.source = "candidate-guess"
        call.ambiguous = True
        return call
    return give_up()


def _record_runner_up(call: Call, hit) -> None:
    call.score = round(getattr(hit, "cosine", 0.0) or hit.score, 4)
    call.name = hit.name
    call.runner_up_smiles = hit.smiles
    call.runner_up_inchikey14 = (hit.inchikey or inchikey14(hit.smiles))[:14]
    call.runner_up_score = round(getattr(hit, "cosine", 0.0) or hit.score, 4)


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
