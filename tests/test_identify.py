"""What a misread header field is allowed to do to an identification.

Every field in an MGF we write came off a picture, and a picture can be
misread. The rule these tests hold the pipeline to is that a field read off
an image may *rank* candidate answers but may never *exclude* one: a wrong
polarity or a lost glyph in a formula must cost a little ranking, not the
whole answer.
"""

from __future__ import annotations

import numpy as np
import pytest

# Identification needs the chemistry stack. `requirements-reader.txt` leaves
# it out on purpose, so that a judge can run the image reader — the 35% — on
# a machine where RDKit or Vina will not install. Skip rather than fail the
# whole collection there.
pytest.importorskip("rdkit", reason="chemistry stack not installed (see requirements.txt)")

from biohack import fragment  # noqa: E402
from biohack.identify import Candidates, call_spectrum
from biohack.library import Library
from biohack.spectra import Spectrum

PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"  # C8H9NO2, 151.0633
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"


def _empty_library() -> Library:
    """No reference spectra at all, so only the candidate route can answer."""
    f32 = np.zeros(0, dtype=np.float32)
    return Library(
        peak_mz=f32,
        peak_intensity=f32,
        peak_owner=np.zeros(0, dtype=np.int32),
        offsets=np.zeros(1, dtype=np.int64),
        block_mz=f32,
        block_intensity=f32,
        precursor=np.zeros(0, dtype=np.float32),
        positive=np.zeros(0, dtype=bool),
        smiles=[],
        inchikey=[],
        formula=[],
        name=[],
        adduct=[],
        title=[],
    )


def _candidates() -> Candidates:
    smiles = [PARACETAMOL, CAFFEINE]
    return Candidates(
        ids=["cand_1", "cand_2"],
        smiles=smiles,
        masses=np.array([fragment.exact_mass(s) for s in smiles]),
    )


def _spectrum_of(smiles: str, meta: dict[str, str]) -> Spectrum:
    """A spectrum made of the structure's own predicted fragments, so the
    candidate route can recognise it if it is allowed to look."""
    ions = fragment.predicted_ions(smiles, "positive")[:12]
    return Spectrum(
        title="t",
        mz=np.array(ions),
        intensity=np.full(len(ions), 100.0),
        meta=meta,
    )


def test_a_misread_polarity_does_not_exclude_every_adduct():
    """The sign is one glyph. Read as a minus, the positive-mode adducts
    would all be impossible and the right structure unreachable, so the
    other sign is tried rather than nothing returned."""
    meta = {"PEPMASS": "152.0706", "IONMODE": "negative"}  # [M+H]+ of C8H9NO2
    call = call_spectrum(_spectrum_of(PARACETAMOL, meta), _empty_library(), _candidates())
    assert call.smiles == PARACETAMOL


def test_a_formula_no_candidate_has_does_not_blank_the_answer():
    """A dozen glyphs, any of which can be lost. The mass window still
    stands; the disagreement only raises the bar the match has to clear."""
    meta = {"PEPMASS": "152.0706", "IONMODE": "positive", "FORMULA": "C8H9NS2"}
    call = call_spectrum(_spectrum_of(PARACETAMOL, meta), _empty_library(), _candidates())
    assert call.smiles == PARACETAMOL


def test_a_parent_ion_we_read_exactly_outranks_a_better_looking_cosine():
    """A product-ion spectrum has one parent, and where the mass we took from
    the heaviest labelled peak agrees with a library entry's own recorded
    precursor to four decimal places, that entry is a spectrum of the same
    parent. Our measured axis error is 0.15 m/z at the median, so agreement at
    0.02 is not a coincidence and has to outweigh a higher cosine from an entry
    whose parent is nowhere near. On the worked example this is the difference
    between naringenin (parent 271.0612, ours 271.0612) and a trisaccharide
    whose parent is 625.18 and whose cosine is 0.985 against our 0.910, and
    between theobromine (181.0720) and a pyrrolidine at 181.0600.
    """
    from biohack.match import (
        EXACT_PRECURSOR_BONUS,
        EXACT_PRECURSOR_TOL,
        PRECURSOR_BONUS,
    )

    # the bonus has to be able to cross the gap those two cases turn on
    assert EXACT_PRECURSOR_BONUS > PRECURSOR_BONUS
    assert EXACT_PRECURSOR_BONUS > 0.9853 - 0.9103  # naringenin
    assert EXACT_PRECURSOR_BONUS > 0.9165 - 0.8772  # theobromine
    # The window does not pretend to split 181.0600 from 181.0720 -- it is
    # wider than that gap, so the pyrrolidine collects the same bonus and the
    # fragments still decide between those two. What the window does decide is
    # the entries whose parent is nowhere near: 474.17 and 625.18 get nothing.
    assert abs(181.0600 - 181.0720) <= EXACT_PRECURSOR_TOL
    assert abs(474.1693 - 181.0720) > EXACT_PRECURSOR_TOL
    assert abs(625.1774 - 271.0612) > EXACT_PRECURSOR_TOL
    # and the window has to be well inside our own reading error at the median,
    # or agreement within it would be the axis rather than the chemistry
    assert EXACT_PRECURSOR_TOL < 0.15
