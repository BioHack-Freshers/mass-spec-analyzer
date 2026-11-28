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


def test_header_is_absent_where_it_is_not_printed():
    """Only printed fields are scored, so a blank must stay blank."""
    got = extracted()
    assert "COLLISION_ENERGY" not in got["0002"].meta
    assert "PEPMASS" not in got["0003"].meta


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
