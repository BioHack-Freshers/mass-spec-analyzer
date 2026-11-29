"""End-to-end checks against the worked example, which ships with its truth.

Those six figures are invented and safe to use, and between them they cover
the single-panel and stacked-panel layouts, inward and outward tick marks,
upright and sideways peak labels, and a caption printed inside the plot.
Each of the three bugs these tests were written for had survived a glance
at the output.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from biohack.extract import extract_image, spectrum_ids
from biohack.glyphs import DIGITS, classify, components
from biohack.metadata import parse
from biohack.spectra import read_mgf

EXAMPLE = Path("submission_files/example_submission_files")
pytestmark = pytest.mark.skipif(
    not (EXAMPLE / "spectra.mgf").exists(), reason="example files not present"
)


def truth() -> dict:
    return {s.title: s for s in read_mgf(EXAMPLE / "spectra.mgf")}


def extracted() -> dict:
    out = {}
    for p in sorted((EXAMPLE / "example_spectra").iterdir()):
        for s in extract_image(p):
            out[s.title] = s
    return out


def test_spectrum_ids_follow_the_brief():
    assert spectrum_ids("0578", 1) == ["0578"]
    assert spectrum_ids("0578", 3) == ["0578a", "0578b", "0578c"]


def test_every_example_spectrum_is_found():
    got = extracted()
    assert set(truth()) <= set(got)


def test_peak_recall_is_high():
    got, want = extracted(), truth()
    recalls = []
    for title, t in want.items():
        s = got[title]
        hits = sum(
            1 for m in t.mz if len(s.mz) and float(np.min(np.abs(s.mz - m))) <= 0.3
        )
        recalls.append(hits / len(t.mz))
    assert float(np.mean(recalls)) > 0.9


def test_no_runaway_false_peaks():
    """A caption inside the plot used to be read as a row of peaks."""
    got, want = extracted(), truth()
    for title, t in want.items():
        assert len(got[title].mz) <= max(12, 2 * len(t.mz)), title


def test_intensities_are_relative_and_sane():
    for s in extracted().values():
        if len(s.intensity) == 0:
            continue
        assert s.intensity.max() == pytest.approx(1.0, abs=1e-6)
        assert s.intensity.min() >= 0.0


def test_header_is_read_where_it_is_printed():
    got = extracted()
    assert got["0001"].meta.get("PEPMASS") == "195.0877"
    assert got["0001"].meta.get("IONMODE") == "positive"
    assert got["0001"].meta.get("FORMULA") == "C8H10N4O2"


def test_header_is_absent_where_nothing_implies_it():
    """A field we can neither read nor derive must stay blank.

    0002 prints no collision energy and is a single panel, so there is no
    sibling to borrow one from. Its polarity is likewise unobtainable: no
    sign, no formula to weigh the precursor against.

    0003's precursor, on the other hand, *is* printed - in the margin
    rather than in a header - and the answer key gives it as 153.0546, so
    an earlier version of this test asserting it stays blank was simply
    wrong.
    """
    got = extracted()
    assert "COLLISION_ENERGY" not in got["0002"].meta
    assert "IONMODE" not in got["0002"].meta
    assert float(got["0003"].meta["PEPMASS"]) == pytest.approx(153.055, abs=0.002)


def test_metadata_parser_handles_each_dialect():
    h = parse(["MS_20230126_691.d: +MS2(275.0485), 40.0eV, 2.48min #763"])
    assert h.precursor_mz == pytest.approx(275.0485)
    assert h.polarity == "positive"
    assert h.collision_energy == pytest.approx(40.0)

    h = parse(["MS2 192.0768 ES+"])
    assert h.precursor_mz == pytest.approx(192.0768)
    assert h.polarity == "positive"

    h = parse(["+ESI Product Ion (515.1160) CE 36"])
    assert h.precursor_mz == pytest.approx(515.1160)
    assert h.collision_energy == pytest.approx(36.0)

    h = parse(["C40H77NO9"])
    assert h.formula == "C40H77NO9"
    assert h.precursor_mz is None


def test_metadata_parser_survives_lookalike_glyphs():
    """O/0 and S/5 are the same shape at twelve pixels; the digits inside a
    number must be repaired without turning MS2 into M52."""
    h = parse(["lH1OHS. MS20230126691d+MS2I27S048Sl.40O6V.248BlM#763"])
    assert h.precursor_mz == pytest.approx(275.0485)
    assert h.collision_energy == pytest.approx(40.0)


def test_glyph_classifier_reads_rendered_digits():
    from PIL import Image, ImageDraw, ImageFont

    from biohack.glyphs import _font_path

    font = ImageFont.truetype(_font_path("DejaVuSans.ttf"), 20)
    for ch in "0123456789":
        img = Image.new("L", (40, 40), 0)
        ImageDraw.Draw(img).text((8, 8), ch, font=font, fill=255)
        a = np.asarray(img, dtype=np.float32) / 255.0
        comps = components(a > 0.4, a)
        assert len(comps) == 1
        assert classify(comps[0], DIGITS)[0] == ch


def test_metadata_parser_handles_the_dialects_found_in_the_real_pile():
    """Six header styles, as the glyph reader actually returns them. Every
    string here is OCR output from the supplied images, not invented: the
    decimal points and underscores are gone, "min" has become "BlM", and
    the e of eV is any round shape going.
    """
    h = parse(["lH1OHS. MS20230126691d+MS2I27S048Sl.40O6V.248BlM#763"])
    assert h.precursor_mz == pytest.approx(275.0485)
    assert h.collision_energy == pytest.approx(40.0)
    assert h.retention_time == pytest.approx(2.48)
    assert h.scan == "763"
    assert h.source_file == "MS_20230126_691.d"

    # a bracket read as a t, and "20.0eV" with the e read as an O
    h = parse(["lM1OMS. JX20190122511d +MS2t2221000l 200OV 1214DIH#1459"])
    assert h.precursor_mz == pytest.approx(222.1000)
    assert h.collision_energy == pytest.approx(20.0)
    assert h.retention_time == pytest.approx(12.14)

    # no brackets at all, and the decimal point of the energy adrift
    h = parse(["MS 2O241111 275.d. +MS2313.9721 F 2O .OCVf 1.97M1H #118O"])
    assert h.precursor_mz == pytest.approx(313.9721)
    assert h.collision_energy == pytest.approx(20.0)
    assert h.retention_time == pytest.approx(1.97)

    # the polarity sign printed after the ionisation, decimal point lost
    h = parse(["2710612 ES-CE30"])
    assert h.precursor_mz == pytest.approx(271.0612)
    assert h.polarity == "negative"
    assert h.collision_energy == pytest.approx(30.0)

    # "Product Ion" with the space gone and the n read as an H
    h = parse(["PFOdUCtIOH(516.7408)"])
    assert h.precursor_mz == pytest.approx(516.7408)

    # the adduct, printed beside the precursor peak
    h = parse(["389.2185lM+Hl+"])
    assert h.adduct == "[M+H]+"
    assert h.polarity == "positive"


def test_a_printed_formula_distinguishes_oxygen_from_zero():
    """The two are one glyph at twelve pixels, so the reading is chosen, not
    read: by mass when a precursor is printed, and otherwise by whether the
    result could be a molecule at all. A formula that already parses must be
    left alone."""
    from biohack.metadata import repair_formula

    assert repair_formula("C40H77NO9", None) == "C40H77NO9"
    # one carbon cannot carry twelve hydrogens
    assert repair_formula("C1OH12N5O6P", None) == "C10H12N5O6P"
    # twelve carbons do not carry twenty nitrogens
    assert repair_formula("C12H18N20", None) == "C12H18N2O"
    # and the printed precursor settles it outright
    assert repair_formula("C8H1ON4O2", 195.0877) == "C8H10N4O2"


def test_printed_only_writes_nothing_the_picture_did_not_state():
    """The brief asks for printed fields. The default also records the few
    that follow from what was printed, and marks them; `--printed-only` is
    the literal reading, and the two must not be confused."""
    from biohack.extract import extract_image

    folder = (
        Path(__file__).resolve().parents[1]
        / "submission_files/example_submission_files/example_spectra"
    )
    image = folder / "0004.png"
    if not image.exists():
        import pytest as _pytest

        _pytest.skip("worked example not present")

    loose = {s.title: s for s in extract_image(image)}
    strict = {s.title: s for s in extract_image(image, printed_only=True)}

    # 0004c prints the collision energy; 0004a and 0004b are the same
    # acquisition, so by default they borrow it and say that they did.
    assert loose["0004c"].meta["COLLISION_ENERGY"] == "40"
    assert loose["0004a"].meta["COLLISION_ENERGY"] == "40"
    assert "collision_energy" in loose["0004a"].diagnostics["derived_fields"]
    assert "COLLISION_ENERGY" not in strict["0004a"].meta

    # and the precursor is inferred from the heaviest peak only by default
    assert "PEPMASS" in loose["0004a"].meta
    assert "PEPMASS" not in strict["0004a"].meta
    assert strict["0004c"].meta["PEPMASS"] == "137.0244"  # this one is printed


def test_a_margin_number_lighter_than_the_fragments_is_not_a_precursor():
    """A four-decimal number printed near the frame edge is a peak label, and
    taking it for the precursor is worse than reading no precursor at all:
    the identification then searches the library around the wrong mass."""
    lines = ["93.0346"]
    # the chart's own peaks all sit at or below it, so it can be the precursor
    assert parse(lines, margin=[True], heaviest=93.0346).precursor_mz == pytest.approx(
        93.0346
    )
    # ... but not when the chart itself carries heavier fragments
    assert parse(lines, margin=[True], heaviest=300.0).precursor_mz is None


def test_a_panel_with_no_peaks_gets_no_precursor_from_a_bare_number():
    """With no peaks there is nothing to check a bare margin number against:
    it could be a figure number or the axis label of the panel above. One
    real figure wrote PEPMASS=336.9307 onto a panel holding no peaks at all.
    A printed formula the number matches is the one thing that vouches for
    it."""
    assert parse(["336.9307"], margin=[True]).precursor_mz is None
    # paracetamol, C8H9NO2 = 151.0633; 152.0706 is [M+H]+
    both = parse(["C8H9NO2", "152.0706"], margin=[False, True])
    assert both.precursor_mz == pytest.approx(152.0706)


def test_a_formula_reading_is_chosen_on_chemical_grounds():
    """O/0, l/1 and S/5 are each one glyph at these sizes, so a printed
    formula is several readings and the right one has to be argued for, not
    read. "Cl4H22N2O3" is a valid chlorine formula and still the wrong
    answer; "C15H10OS" is a valid sulfur formula and still the wrong answer.
    """
    from biohack.metadata import repair_formula

    assert repair_formula("Cl4H22N2O3", None) == "C14H22N2O3"
    assert repair_formula("Cl8H32O16", None) == "C18H32O16"
    assert repair_formula("C15H1OO5", None) == "C15H10O5"
    # a bracket pair standing in for an O, and a trailing full stop
    assert repair_formula("Cl4H22N2()3.", None) == "C14H22N2O3"
    # a genuine heteroatom survives: the alternative readings are worse
    assert repair_formula("C10H9Cl2NO2", None) == "C10H9Cl2NO2"
    assert repair_formula("C40H77NO9S", None) == "C40H77NO9S"


def test_an_axis_can_be_fitted_on_the_printed_labels_alone():
    """When the tick values will not fit -- an open frame, a thin rule, a
    figure whose tick labels do not read -- a panel used to contribute
    nothing at all, however many peaks it drew. The printed masses sit over
    their own stems, so they can calibrate the panel by themselves."""
    from biohack.layout import Panel
    from biohack.peaks import fit_axis_to_labels

    panel = Panel(top=0, baseline=800, left=100, right=2100)
    stems = [200.0, 500.0, 900.0, 1400.0, 2000.0]
    # mass = 0.25 * x + 50
    labels = [(200.0, 100.0), (900.0, 275.0), (2000.0, 550.0)]
    axis = fit_axis_to_labels(stems, labels, panel)
    assert axis is not None
    assert axis.slope == pytest.approx(0.25, abs=1e-6)
    assert axis.mz(1400.0) == pytest.approx(400.0, abs=0.01)


def test_text_printed_inside_the_plot_does_not_become_the_axis():
    """Not every number near a trace is a peak label: a collision energy, a
    retention time or a precursor printed in the corner all read as numbers,
    and with no ticks to check them against the labels have to agree among
    themselves. Three real labels outvote two stray ones here; two labels
    alone cannot be checked at all, so a lone disagreement is fatal."""
    from biohack.layout import Panel
    from biohack.peaks import fit_axis_to_labels

    panel = Panel(top=0, baseline=800, left=100, right=2100)
    stems = [200.0, 500.0, 900.0, 1400.0, 2000.0]
    good = [(200.0, 100.0), (900.0, 275.0), (2000.0, 550.0)]
    junk = [(500.0, 25.0), (1400.0, 2024.1)]  # a collision energy and a date
    axis = fit_axis_to_labels(stems, good + junk, panel)
    assert axis is not None
    assert axis.slope == pytest.approx(0.25, abs=1e-6)

    # and with nothing but the two stray numbers there is no answer to give
    assert fit_axis_to_labels(stems, junk, panel) is None


def test_a_peak_at_a_negative_mass_is_never_reported():
    """Twelve figures in the pile came out with a tick fit of the wrong
    sign -- 0886 had all twenty of its peaks at negative mass, and 64 figures
    carried at least one such peak between them. A negative m/z is not a
    noisy reading, it is an impossible one: no library entry can match it and
    nothing downstream can use it, so it does not leave the extractor."""
    from biohack.extract import drop_impossible

    class P:
        def __init__(self, mz):
            self.mz = mz

    kept = drop_impossible([P(-4749.58), P(0.0), P(91.0545), P(175.0756)])
    assert [q.mz for q in kept] == [91.0545, 175.0756]
    assert drop_impossible([]) == []
