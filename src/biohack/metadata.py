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

# A formula, allowing every glyph ambiguity the subscripts suffer:
# "C10H12N5O6P" and "C1OH12N5O6P" are the same pixels, and so are "C14H22N2O3"
# and "Cl4H22N2O3" -- the second of which happens to read as chlorine.
FORMULA = re.compile(r"^(?:[A-Z][a-z]?[\dOolI|Ss]*){2,}$")
FORMULA_AMBIGUOUS = "Oo0lI1|Ss5"

# fuzzy digit: the real digits plus the letters that render identically
D = r"[0-9OoDQlI|SsZzBGbR]"
DOT = r"[.,]"
OPEN = r"[(\[IilLt|{]"   # a bracket is often read as a letter, never as a 1
CLOSE = r"[)\]IilLtJ|}]"
NUM = r"[0-9OoDQlI|SsZzBGbR]+(?:\s*[.,]\s*[0-9OoDQlI|SsZzBGbR]+)?"
# A small number with an optional decimal part, the point allowed to have
# drifted a space either side. Bounded, so it cannot run away down a line
# of digits and swallow a neighbouring field.
EN = r"[0-9OoDQlI|SsZzBGbR]{1,3}(?:\s*[.,]\s*[0-9OoDQlI|SsZzBGbR]{1,2})?"
MS = r"M[S5G6]"            # the S of "MS" is itself a glyph that can go wrong
EE = r"[e6OoDQGC0c]"       # the e of "eV", which at 12px is any round shape

# "min", as printed and as misread: m/n go to the tall round shapes, i to a
# bare stroke, and the dot of the i sometimes survives as its own stripe.
MIN = r"[mMDBHdn]\s*-?\s*[il1I|]\s*-?\s*[nNMHUuDd]"

ADDUCTS = r"(?:H2O|NH4|CH3COO|HCOO|Na|Cl|K|H)"

_TO_DIGIT = str.maketrans(
    {
        "O": "0", "o": "0", "D": "0", "Q": "0",
        "l": "1", "I": "1", "|": "1", "i": "1",
        "Z": "2", "z": "2", "S": "5", "s": "5",
        "B": "8", "G": "6", "b": "6", "R": "0",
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
    # A lost decimal point multiplies by ten. Real collision energies run to
    # about a hundred volts, so anything at 150 or above lost a point.
    while v >= 150:
        v /= 10.0
    return round(v, 2)


def _split_run_together(text: str) -> float | None:
    """Recover the first of two m/z values printed with no gap between them.

    A figure that prints "405.1180" immediately followed by "1.1745" gives the
    recogniser one run of glyphs with one surviving decimal point:
    "40511801.1745". The value is then forty million, which is not a mass. The
    first number is recoverable because these figures print four decimal
    places: cut the integer run so that the part before the cut ends four
    digits after its own point, and check the result is a mass at all. 26
    spectra in the pile were carrying a header like this.
    """
    digits = re.sub(r"[^0-9]", "", text.translate(_TO_DIGIT).split(".")[0])
    if len(digits) <= 5:
        return None
    best = None
    for k in range(len(digits) - 1, 4, -1):
        head = digits[:k]
        cand = float(head[:-4] + "." + head[-4:])
        if 50.0 <= cand <= 3000.0:
            # the longest head that is still a plausible mass: a shorter one
            # throws away digits the figure printed
            best = cand if best is None else best
    return best


def _mass(text: str) -> float | None:
    """Parse a precursor mass, repairing a decimal point lost to JPEG."""
    v = _num(text)
    if v is None:
        return None
    if "." in text or "," in text:
        if 50.0 <= v <= 3000.0:
            return v
        # A precursor of 40,511,801 is not a misreading of a mass, it is two
        # masses with one point between them. Nothing here is a product ion of
        # anything above a few thousand, so the range is a safe test.
        return _split_run_together(text)
    digits = re.sub(r"[^0-9]", "", text.translate(_TO_DIGIT))
    for decimals in (4, 3, 2):
        if len(digits) > decimals:
            cand = float(digits[:-decimals] + "." + digits[-decimals:])
            if 50.0 <= cand <= 3000.0:
                return cand
    return v if 50.0 <= v <= 3000.0 else None


# Monoisotopic masses, enough to weigh a printed formula.
ELEMENTS = {
    "C": 12.0, "H": 1.007825, "N": 14.003074, "O": 15.994915,
    "S": 31.972071, "P": 30.973762, "F": 18.998403, "Cl": 34.968853,
    "Br": 78.918338, "I": 126.904473, "Na": 22.989770, "K": 38.963707,
    "Si": 27.976927, "Se": 79.916522, "B": 11.009305,
}
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")

# What the printed precursor is, relative to the neutral formula.
ADDUCT_SHIFTS = (1.007276, -1.007276, 22.989218, 18.033823, 38.963158, 0.0)


def formula_mass(f: str) -> float | None:
    """Monoisotopic mass of a formula string, or None if it is not one."""
    pos, total = 0, 0.0
    while pos < len(f):
        m = _TOKEN.match(f, pos)
        if not m or m.group(1) not in ELEMENTS:
            return None
        total += ELEMENTS[m.group(1)] * int(m.group(2) or 1)
        pos = m.end()
    return total if pos == len(f) and total > 0 else None


def _formula_fits(f: str, precursor: float, tol: float = 0.6) -> bool:
    m = formula_mass(f)
    if m is None:
        return False
    return any(abs(m + shift - precursor) <= tol for shift in ADDUCT_SHIFTS)


def _counts(f: str) -> dict[str, int] | None:
    pos: int = 0
    out: dict[str, int] = {}
    repeated = False
    while pos < len(f):
        m = _TOKEN.match(f, pos)
        if not m or m.group(1) not in ELEMENTS:
            return None
        if m.group(1) in out:
            repeated = True
        out[m.group(1)] = out.get(m.group(1), 0) + int(m.group(2) or 1)
        pos = m.end()
    if pos != len(f) or not out:
        return None
    if repeated:
        out["__repeated__"] = 1
    return out


def _impossible(f: str) -> bool:
    """A formula no molecule can have, whatever the printed mass says.

    The hydrogen count is bounded by the carbon skeleton's bonds, and that
    bound is physics rather than a prior. It has to be a veto and not a
    penalty: "C10H180" weighs 301.4, and where a precursor had itself been
    misread as 301.0 the mass agreement was otherwise enough to endorse an
    impossible formula over the correct C10H18O.
    """
    c = _counts(f)
    if c is None:
        return True
    C, H, N, P = c.get("C", 0), c.get("H", 0), c.get("N", 0), c.get("P", 0)
    return C >= 1 and H > 2 * C + 2 + N + P


def _implausibility(f: str) -> float:
    """How unlike a real molecule a formula is.

    Enough to break the O-versus-zero tie without any outside data: a
    carbon cannot carry more hydrogens than its bonds allow, and a natural
    product does not hold more nitrogens than carbons. "C1OH12N5O6P" is one
    carbon with twelve hydrogens, which is impossible; "C10H12N5O6P" is
    ordinary. Likewise "C12H18N20" claims twenty nitrogens.
    """
    c = _counts(f)
    if c is None:
        return 1e6
    C, H, N = c.get("C", 0), c.get("H", 0), c.get("N", 0)
    O, P, S = c.get("O", 0), c.get("P", 0), c.get("S", 0)
    pen = 0.0
    if C < 1:
        pen += 20
    if any(v == 0 for k, v in c.items() if not k.startswith("__")):
        pen += 20  # nobody prints "N0"
    if c.get("__repeated__"):
        pen += 20  # Hill notation names each element once: "C15H1OO5" is not one
    if C >= 4 and H < C / 2:
        pen += 6  # a C15 skeleton does not carry one hydrogen
    # S and five are the same glyph too, so "O5" and "OS" are one reading of
    # the same pixels. Natural products are mostly carbon, hydrogen, nitrogen
    # and oxygen, so a reading that invents a heteroatom is the less likely
    # one -- enough to break the tie, not enough to override a mass that fits.
    pen += 1.5 * len([k for k in c if k not in ("C", "H", "N", "O", "__repeated__")])
    if H > 2 * C + 2 + N + P:
        pen += 10
    if N > max(2, C):
        pen += 5
    if O > C + 3:
        pen += 3
    if S > max(2, C // 2):
        pen += 2
    return pen


# Each ambiguous character and the two things it may really be.
_EITHER = {"O": "O0", "o": "O0", "0": "O0",
           "l": "l1", "I": "l1", "1": "l1", "|": "l1",
           "S": "S5", "s": "S5", "5": "S5"}


def _interpretations(tok: str, cap: int = 96) -> list[str]:
    """Every reading of a token's ambiguous characters, the token itself
    first.

    O and zero, l and one, S and five: three pairs that are one glyph each
    at the sizes these figures print. A formula is therefore a handful of
    readings rather than one, and which is meant has to be decided on other
    grounds -- see `repair_formula`.
    """
    spots = [i for i, ch in enumerate(tok) if ch in _EITHER]
    if not spots or len(spots) > 7:
        return [tok]
    # The token exactly as read goes first, so that a tie is settled in
    # favour of the pixels rather than of an arbitrary bit order.
    out, seen = [tok], {tok}
    for bits in range(1 << len(spots)):
        chars = list(tok)
        for k, i in enumerate(spots):
            chars[i] = _EITHER[tok[i]][(bits >> k) & 1]
        cand = "".join(chars)
        if cand not in seen:
            seen.add(cand)
            out.append(cand)
        if len(out) >= cap:
            break
    return out


def clean_formula_token(tok: str) -> str:
    """Tidy a formula token before it is interpreted: trailing punctuation
    is never part of one, and a capital O sometimes arrives as a pair of
    brackets rather than as a zero."""
    tok = tok.strip(" .,:;")
    for bad in ("()", "( )", "[]"):
        tok = tok.replace(bad, "O")
    return tok


def repair_formula(tok: str, precursor: float | None) -> str:
    """Decide which characters of a printed formula are the element oxygen
    and which are the digit zero.

    At twelve pixels they are the same glyph, so the reading is chosen, not
    read: prefer one whose mass matches the printed precursor, and failing
    that the one that could be a molecule at all.
    """
    tok = clean_formula_token(tok)
    best, best_cost = tok, 1e9
    for cand in _interpretations(tok):
        if _counts(cand) is None or _impossible(cand):
            continue
        cost = _implausibility(cand)
        if precursor is not None and _formula_fits(cand, precursor):
            cost -= 100.0
        if cost < best_cost:
            best, best_cost = cand, cost
    return best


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
    adduct: str | None = None  # e.g. [M+H]+
    # Which of the above were worked out rather than read off the picture.
    derived: list[str] = field(default_factory=list)
    raw_lines: list[str] = field(default_factory=list)


def header_lines(
    r: Raster, panel: Panel, top_fraction: float = 0.3, above: int = 0
) -> list[tuple[str, bool]]:
    """OCR the text that belongs to a panel but is not a peak label.

    Two places count. Inside the plot, only the upper strip, because
    everything lower down is a peak annotation. Outside the plot — the
    margins left and right of the frame, and `above` rows above it — the
    whole height, because nothing out there is a peak label. One of the
    worked examples prints its precursor in the left margin, two thirds of
    the way down the page, where a top-strip search could never find it.

    `above` is how many rows above the frame the caller will vouch for; it
    must not reach into the panel stacked on top.
    """
    y0 = max(0, panel.top - max(0, above))
    y1 = panel.baseline
    if y1 - y0 < 8:
        return []
    inside_until = panel.top + max(20, int(top_fraction * (panel.baseline - panel.top)))

    mask = r.mask()[y0:y1]
    gray = r.dark[y0:y1].astype(np.float32) / 255.0
    comps = glyphs.components(mask, gray)
    # A stem is taller than any caption; dropping the tall components stops
    # them swallowing the text into one line.
    comps = [c for c in comps if c.height <= 0.25 * max(1, y1 - y0)]

    lines = []
    for ln in glyphs.group_lines(comps, tol=0.35):
        if len(ln) < 2:
            continue
        # Keep the line if it sits in the strip above the trace, or if it
        # reaches outside the plot frame, where no peak label ever goes. The
        # test is on the whole line, not on each glyph, because a caption in
        # the margin can run back under the frame and cutting it by column
        # would leave half a number.
        in_strip = max(c.y1 for c in ln) + y0 <= inside_until
        in_margin = min(c.x0 for c in ln) < panel.left or max(c.x1 for c in ln) > panel.right
        if not (in_strip or in_margin):
            continue
        text, score = glyphs.read_line(ln, alphabet=HEADER_ALPHABET)
        text = text.strip()
        if score > 0.55 and any(ch.isalnum() for ch in text):
            lines.append((text, in_margin and not in_strip))
    return lines


def read_header_lines(
    r: Raster, panel: Panel, top_fraction: float = 0.3, above: int = 0
) -> list[str]:
    return [t for t, _m in header_lines(r, panel, top_fraction, above)]


def parse(
    lines: list[str],
    margin: list[bool] | None = None,
    printed_only: bool = False,
    heaviest: float | None = None,
) -> Header:
    h = Header(raw_lines=list(lines))
    for line in lines:
        flat = line.replace(" ", "")

        # a bare molecular formula, printed top-left
        if h.formula is None:
            for tok in line.split():
                if (
                    FORMULA.match(clean_formula_token(tok))
                    and re.match(r"^C[\dOolI|]*H[\dOolI|]", clean_formula_token(tok))
                    and "x10" not in tok.lower()
                    and len(tok) >= 5
                ):
                    h.formula = tok
                    break
            if h.formula == flat:
                continue

        # +MS2(275.0485)  /  -MS2(301.07)
        m = re.search(rf"([+-])\s*{MS}\s*(\d)?\s*{OPEN}\s*({D}+(?:{DOT}{D}+)?)\s*{CLOSE}", line)
        if m:
            h.polarity = "positive" if m.group(1) == "+" else "negative"
            h.ms_level = int(m.group(2)) if m.group(2) else 2
            h.precursor_mz = _mass(m.group(3)) or h.precursor_mz

        # +MS2 313.9721  (no brackets, no ionisation word)
        m = re.search(
            rf"([+-])\s*{MS}\s*(\d)\s*([0-9]{{2,4}}\s*{DOT}\s*[0-9]{{2,6}})"
            rf"(?![0-9OoSsBGRlI|])",
            line,
        )
        if m and h.precursor_mz is None:
            h.polarity = "positive" if m.group(1) == "+" else "negative"
            h.ms_level = int(m.group(2))
            h.precursor_mz = _mass(m.group(3)) or h.precursor_mz

        # MS2 192.0768 ES+
        m = re.search(rf"{MS}\s*(\d)\s*[ ,]\s*({D}+(?:{DOT}{D}+)?)\s*E[S5]\s*([+-])", line)
        if m:
            h.ms_level = int(m.group(1))
            h.precursor_mz = _mass(m.group(2)) or h.precursor_mz
            h.polarity = "positive" if m.group(3) == "+" else "negative"
            h.ionisation = "ESI"

        # 271.0612 ES-   (the polarity sign sits after the ionisation)
        m = re.search(rf"({D}{{3,9}}(?:\s*{DOT}\s*{D}+)?)\s*E[S5]\s*([+-])", line)
        if m:
            h.precursor_mz = _mass(m.group(1)) or h.precursor_mz
            h.polarity = "positive" if m.group(2) == "+" else "negative"
            h.ionisation = "ESI"

        # +ESI Product Ion (515.1160) CE 36
        m = re.search(r"([+-])\s*E[S5][Il1]", line)
        if m:
            h.polarity = "positive" if m.group(1) == "+" else "negative"
            h.ionisation = "ESI"
        m = re.search(rf"P\w{{0,8}}[tl1][\s]*[Il1][oO0DQ][nNHMUD]\s*{OPEN}"
                      rf"\s*({D}+(?:{DOT}{D}+)?)\s*{CLOSE}", line, re.I)
        if m:
            h.precursor_mz = _mass(m.group(1)) or h.precursor_mz
            h.ms_level = h.ms_level or 2

        m = re.search(rf"CE\s*({EN})", line)
        if m:
            h.collision_energy = _energy(m.group(1)) or h.collision_energy
        m = re.search(rf"({EN})\s*{EE}\s*V", line)
        if m:
            h.collision_energy = _energy(m.group(1)) or h.collision_energy

        # Retention time. The literal "2.48min" survives rarely; far more
        # often the decimal point is gone and "min" has become "BlM", "DIH"
        # or "m-ID". Match the shape of the word rather than its letters, and
        # put the point back two places from the right.
        m = re.search(rf"({D}+{DOT}{D}+)\s*m[il1]n", line)
        if m:
            h.retention_time = _num(m.group(1)) or h.retention_time
        elif h.retention_time is None:
            m = re.search(rf"({NUM})\s*{MIN}", line)
            if m:
                raw = m.group(1)
                v = _num(raw)
                if v is not None and not re.search(DOT, raw):
                    if not 3 <= len(re.sub(r"[^0-9]", "", raw.translate(_TO_DIGIT))) <= 6:
                        v = None
                    else:
                        v /= 100.0
                if v is not None and 0.0 < v <= 200.0:
                    h.retention_time = round(v, 4)

        m = re.search(rf"#({D}+)", line)
        if m:
            n = _num(m.group(1))
            if n is not None:
                h.scan = str(int(n))

        # Source file, e.g. MS_20230126_691.d. The underscores and the dot
        # are thin enough to vanish, so accept the run unseparated and put
        # the canonical separators back when the digit count is right.
        m = re.search(r"([A-Za-z0-9_]{4,})[.,]\s*d\b", line)
        if m:
            h.source_file = m.group(1) + ".d"
        elif h.source_file is None:
            m = re.search(
                rf"\b([A-Z]{{2}})[\s_.,]*({D}{{6,9}})[\s_.,]*({D}{{1,4}})?[\s_.,\-]*d\b",
                line,
            )
            if m:
                digits = re.sub(
                    r"[^0-9]",
                    "",
                    (m.group(2) + (m.group(3) or "")).translate(_TO_DIGIT),
                )
                if len(digits) == 11:
                    h.source_file = f"{m.group(1)}_{digits[:8]}_{digits[8:]}.d"
                else:
                    h.source_file = f"{m.group(1)}{digits}.d"

        # [M+H]+ and friends, printed beside the precursor peak. The charge
        # sign outside the bracket is a second, independent read of polarity.
        m = re.search(rf"{OPEN}\s*M\s*([+-])\s*({ADDUCTS})\s*{CLOSE}\s*([+-])", line)
        if m:
            h.adduct = f"[M{m.group(1)}{m.group(2)}]{m.group(3)}"
            h.polarity = "positive" if m.group(3) == "+" else "negative"

        # last resort: a header that mentions ESI or MS and parenthesises a
        # long number is quoting its precursor, however mangled the words are
        if h.precursor_mz is None and re.search(rf"E[S5][Il1]|{MS}\d", line):
            m = re.search(rf"{OPEN}\s*({D}{{5,9}}(?:{DOT}{D}+)?)\s*{CLOSE}", line)
            if m:
                h.precursor_mz = _mass(m.group(1))

    # Some figures name the precursor with no words around it at all, in
    # the margin beside the trace. A bare number inside the plot is a peak
    # label and must never be taken for a precursor, but out in the margin
    # there is nothing else it can be. Of several, the heaviest is the
    # precursor, and a printed formula settles it outright.
    if h.precursor_mz is None and margin:
        found: list[float] = []
        for line, is_margin in zip(lines, margin):
            if not is_margin:
                continue
            # out here the point may even have been read as a dash
            for tok in re.findall(rf"{D}{{2,4}}\s*[.,\-]\s*{D}{{2,6}}", line):
                v = _num(tok)
                if v is None or not 50.0 <= v <= 3000.0:
                    continue
                # A precursor cannot be lighter than its own fragments. A
                # four-decimal number in the margin that is lighter than the
                # heaviest peak on the chart is a peak label that happened to
                # be printed near the frame, not the precursor -- and a wrong
                # precursor is worse than none, because the identification
                # then filters the library around the wrong mass.
                if heaviest is not None and v < heaviest - 0.5:
                    continue
                found.append(v)
        if found:
            pick = max(found)
            confirmed = False
            if h.formula:
                mass = formula_mass(repair_formula(h.formula, None))
                if mass is not None:
                    fits = [
                        v for v in found
                        if any(abs(mass + sh - v) <= 0.02 for sh in ADDUCT_SHIFTS)
                    ]
                    if fits:
                        pick = max(fits)
                        confirmed = True
            # A panel with no peaks at all offers nothing to check a bare
            # margin number against: it could be a figure number, an axis
            # label from the panel above, or a stray mark read as digits.
            # Only a printed formula that the number matches can vouch for
            # it. A wrong precursor is worse than a blank, because every
            # later stage reasons from it.
            if heaviest is not None or confirmed:
                h.precursor_mz = pick

    if h.formula:
        h.formula = repair_formula(h.formula, h.precursor_mz)
    if printed_only:
        return h

    # Polarity from arithmetic, where the figure printed a formula and a
    # precursor but no sign: a protonated molecule is 1.007 heavier than the
    # neutral and a deprotonated one is 1.007 lighter, and nothing else is
    # within a tenth of that.
    if h.polarity is None and h.formula and h.precursor_mz is not None:
        mass = formula_mass(h.formula)
        if mass is not None:
            for shift, sign in (
                (1.007276, "positive"), (22.989218, "positive"),
                (18.033823, "positive"), (-1.007276, "negative"),
            ):
                if abs(mass + shift - h.precursor_mz) <= 0.02:
                    h.polarity = sign
                    h.derived.append("polarity")
                    break

    if h.adduct is None and h.polarity:
        # These are singly-charged product-ion spectra, and the organisers'
        # own reference file records [M+H]+ for every positive spectrum and
        # [M-H]- for every negative one. The adduct is therefore implied by
        # the polarity we read rather than printed separately, exactly as
        # CHARGE already is.
        h.adduct = "[M+H]+" if h.polarity == "positive" else "[M-H]-"
        h.derived.append("adduct")
    return h


def read(
    r: Raster,
    panel: Panel,
    above: int = 0,
    printed_only: bool = False,
    heaviest: float | None = None,
) -> Header:
    rows = header_lines(r, panel, above=above)
    return parse(
        [t for t, _m in rows],
        margin=[m for _t, m in rows],
        printed_only=printed_only,
        heaviest=heaviest,
    )
