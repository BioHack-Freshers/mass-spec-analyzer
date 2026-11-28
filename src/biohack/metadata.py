"""Read the header text a figure prints and turn it into MGF fields.

Only what the picture actually shows gets recorded. The brief scores the
header on the fields that were printed, so inventing a plausible adduct or
collision energy would be guessing dressed up as data.

The styles in the pile print their headers in a few recognisable dialects:

    MS_20230126_691.d: +MS2(275.0485), 40.0eV, 2.48min #763
    JX_20250315_769.d: +MS2(207.1492), 13.38min #934
    +ESI Product Ion (515.1160) CE 36
    MS2 192.0768 ES+
    C40H77NO9            (a molecular formula, top left)
    x10^4 / Intens.      (an intensity scale, not metadata)

At twelve pixels a capital O and a zero are the same shape, and so are S/5,
l/1 and a bracket. Rather than guess globally, every pattern below spells
its numeric positions with a fuzzy digit class and translates only what it
captures, so "MS2" keeps its S while "27S048S" becomes 275.0485.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from . import glyphs
from .layout import Panel
from .raster import Raster

HEADER_ALPHABET = (
    "0123456789.,+-()[]/:#%"
    "abcdefghijklmnopqrstuvwxyz"
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
)

FORMULA = re.compile(r"^(?:[A-Z][a-z]?\d*){2,}$")

# fuzzy digit: the real digits plus the letters that render identically
D = r"[0-9OoDQlI|SsZzBGb]"
DOT = r"[.,]"
OPEN = r"[(\[IilL|]"   # a bracket is often read as a letter, never as a 1
CLOSE = r"[)\]IilL|]"

_TO_DIGIT = str.maketrans(
    {
        "O": "0", "o": "0", "D": "0", "Q": "0",
        "l": "1", "I": "1", "|": "1", "i": "1",
        "Z": "2", "z": "2", "S": "5", "s": "5",
        "B": "8", "G": "6", "b": "6",
        ",": ".",
    }
)


def _num(text: str) -> float | None:
    """Translate a captured numeric run and parse it."""
    t = text.translate(_TO_DIGIT)
    t = re.sub(r"[^0-9.]", "", t)
    if not t:
        return None
    try:
        return float(t)
    except ValueError:
        return None


def _energy(text: str) -> float | None:
    """Collision energies are tens of eV; a lost decimal point gives 400."""
    v = _num(text)
    if v is None:
        return None
    while v > 200:
        v /= 10.0
    return round(v, 2)


def _mass(text: str) -> float | None:
    """Parse a precursor mass, repairing a decimal point lost to JPEG."""
    v = _num(text)
    if v is None:
        return None
    if "." in text or "," in text:
        return v
    digits = re.sub(r"[^0-9]", "", text.translate(_TO_DIGIT))
    for decimals in (4, 3, 2):
        if len(digits) > decimals:
            cand = float(digits[:-decimals] + "." + digits[-decimals:])
            if 50.0 <= cand <= 3000.0:
                return cand
    return v if 50.0 <= v <= 3000.0 else None


@dataclass
class Header:
    precursor_mz: float | None = None
    polarity: str | None = None  # "positive" / "negative"
    collision_energy: float | None = None
    ms_level: int | None = None
    formula: str | None = None
    retention_time: float | None = None
    scan: str | None = None
    source_file: str | None = None
    ionisation: str | None = None  # e.g. ESI
    raw_lines: list[str] = field(default_factory=list)


def read_header_lines(r: Raster, panel: Panel, top_fraction: float = 0.3) -> list[str]:
    """OCR the text in the upper part of a panel, where headers live."""
    y0 = panel.top
    y1 = panel.top + max(20, int(top_fraction * (panel.baseline - panel.top)))
    x0, x1 = panel.left, panel.right + 1
    mask = r.mask()[y0:y1, x0:x1]
    gray = r.dark[y0:y1, x0:x1].astype(np.float32) / 255.0
    comps = glyphs.components(mask, gray)
    comps = [c for c in comps if c.height <= 0.5 * (y1 - y0)]
    lines = []
    for ln in glyphs.group_lines(comps, tol=0.35):
        if len(ln) < 2:
            continue
        text, score = glyphs.read_line(ln, alphabet=HEADER_ALPHABET)
        text = text.strip()
        if score > 0.55 and any(ch.isalnum() for ch in text):
            lines.append(text)
    return lines


def parse(lines: list[str]) -> Header:
    h = Header(raw_lines=list(lines))
    for line in lines:
        flat = line.replace(" ", "")

        # a bare molecular formula, printed top-left
        if h.formula is None:
            for tok in line.split():
                if (
                    FORMULA.match(tok)
                    and re.match(r"^C\d*H\d", tok)
                    and "x10" not in tok.lower()
                    and len(tok) >= 5
                ):
                    h.formula = tok
                    break
            if h.formula == flat:
                continue

        # +MS2(275.0485)  /  -MS2(301.07)
        m = re.search(rf"([+-])\s*M[S5]\s*(\d)?\s*{OPEN}\s*({D}+(?:{DOT}{D}+)?)\s*{CLOSE}", line)
        if m:
            h.polarity = "positive" if m.group(1) == "+" else "negative"
            h.ms_level = int(m.group(2)) if m.group(2) else 2
            h.precursor_mz = _mass(m.group(3)) or h.precursor_mz

        # MS2 192.0768 ES+
        m = re.search(rf"M[S5]\s*(\d)\s+({D}+{DOT}{D}+)\s*E[S5]\s*([+-])", line)
        if m:
            h.ms_level = int(m.group(1))
            h.precursor_mz = _mass(m.group(2)) or h.precursor_mz
            h.polarity = "positive" if m.group(3) == "+" else "negative"
            h.ionisation = "ESI"

        # +ESI Product Ion (515.1160) CE 36
        m = re.search(r"([+-])\s*E[S5][Il1]", line)
        if m:
            h.polarity = "positive" if m.group(1) == "+" else "negative"
            h.ionisation = "ESI"
        m = re.search(rf"P[rl1]od[uv]c[tl1]\s*[Il1]on\s*{OPEN}\s*({D}+(?:{DOT}{D}+)?)\s*{CLOSE}",
                      line, re.I)
        if m:
            h.precursor_mz = _mass(m.group(1)) or h.precursor_mz
            h.ms_level = h.ms_level or 2

        m = re.search(rf"CE\s*({D}{{1,3}}(?:{DOT}{D}{{1,2}})?)", line)
        if m:
            h.collision_energy = _energy(m.group(1)) or h.collision_energy
        m = re.search(rf"({D}{{1,3}}(?:{DOT}{D}{{1,2}})?)\s*[e6]V", line)
        if m:
            h.collision_energy = _energy(m.group(1)) or h.collision_energy

        m = re.search(rf"({D}+{DOT}{D}+)\s*m[il1]n", line)
        if m:
            h.retention_time = _num(m.group(1)) or h.retention_time

        m = re.search(rf"#({D}+)", line)
        if m:
            n = _num(m.group(1))
            if n is not None:
                h.scan = str(int(n))

        m = re.search(r"([A-Za-z0-9_]{4,})[.,]\s*d\b", line)
        if m:
            h.source_file = m.group(1) + ".d"

        # last resort: a header that mentions ESI or MS and parenthesises a
        # long number is quoting its precursor, however mangled the words are
        if h.precursor_mz is None and re.search(r"E[S5][Il1]|M[S5]\d", line):
            m = re.search(rf"{OPEN}\s*({D}{{5,9}}(?:{DOT}{D}+)?)\s*{CLOSE}", line)
            if m:
                h.precursor_mz = _mass(m.group(1))
    return h


def read(r: Raster, panel: Panel) -> Header:
    return parse(read_header_lines(r, panel))
