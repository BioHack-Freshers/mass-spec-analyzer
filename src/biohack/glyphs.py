"""A small, self-contained OCR for figure text.

The figures are vector renderings, so every character is a crisp glyph from
one of a handful of fonts. That makes a template matcher both simpler and
more accurate than a general OCR engine, and it keeps the pipeline free of
model weights, network calls and external binaries.

The matcher works at the glyph's own scale: we measure the height of the
connected component, render each candidate character at the font size that
reproduces that height, and score by normalised cross-correlation with a
one-pixel search for the best alignment. Antialiasing is signal, not noise,
so everything is done on greyscale rather than a binary mask.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage

DIGITS = "0123456789."
ALPHABET = (
    "0123456789"
    ".,+-()[]/:#%<>=*"
    "abcdefghijklmnopqrstuvwxyz"
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
)

FONT_FILES = [
    "DejaVuSans.ttf",
    "DejaVuSerif.ttf",
    "DejaVuSansMono.ttf",
    "STIXGeneral.ttf",
    "cmr10.ttf",
    "cmss10.ttf",
]

PROBE_SIZE = 100


def _font_dir() -> str:
    import matplotlib

    return os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data", "fonts", "ttf")


@lru_cache(maxsize=None)
def _font_path(name: str) -> str | None:
    p = os.path.join(_font_dir(), name)
    return p if os.path.exists(p) else None


def _render_glyph(path: str, size: int, ch: str) -> np.ndarray | None:
    """Antialiased glyph, cropped to its ink, as float 0..1."""
    font = ImageFont.truetype(path, size)
    pad = size * 2
    img = Image.new("L", (pad * 2, pad * 2), 0)
    ImageDraw.Draw(img).text((pad // 2, pad // 2), ch, font=font, fill=255)
    a = np.asarray(img, dtype=np.float32) / 255.0
    ys, xs = np.nonzero(a > 0.12)
    if len(ys) == 0:
        return None
    return a[ys.min() : ys.max() + 1, xs.min() : xs.max() + 1]


@lru_cache(maxsize=None)
def _digit_ratio(name: str) -> float:
    """Height of '0' at PROBE_SIZE, as a fraction of the font size."""
    path = _font_path(name)
    g = _render_glyph(path, PROBE_SIZE, "0")
    return g.shape[0] / PROBE_SIZE if g is not None else 0.7


@lru_cache(maxsize=160)
def _bank(name: str, size: int, alphabet: str) -> tuple:
    path = _font_path(name)
    if path is None:
        return ()
    out = []
    for ch in alphabet:
        g = _render_glyph(path, size, ch)
        if g is not None:
            out.append((ch, g))
    return tuple(out)


MAX_GLYPH_HEIGHT = 72  # taller "text" is furniture, not a character


def _banks_for_height(height: int, alphabet: str):
    if not (4 <= height <= MAX_GLYPH_HEIGHT):
        return
    for name in FONT_FILES:
        if _font_path(name) is None:
            continue
        size = int(round(height / _digit_ratio(name)))
        for s in (size - 1, size, size + 1):
            if s >= 4:
                yield name, _bank(name, s, alphabet)


def _ncc(a: np.ndarray, b: np.ndarray, shift: int = 1) -> float:
    """Best normalised cross-correlation over small translations."""
    h = max(a.shape[0], b.shape[0]) + 2 * shift
    w = max(a.shape[1], b.shape[1]) + 2 * shift
    best = -1.0
    pa = np.zeros((h, w), dtype=np.float32)
    pa[shift : shift + a.shape[0], shift : shift + a.shape[1]] = a
    na = np.linalg.norm(pa)
    if na == 0:
        return 0.0
    for dy in range(0, 2 * shift + 1):
        for dx in range(0, 2 * shift + 1):
            if dy + b.shape[0] > h or dx + b.shape[1] > w:
                continue
            pb = np.zeros((h, w), dtype=np.float32)
            pb[dy : dy + b.shape[0], dx : dx + b.shape[1]] = b
            nb = np.linalg.norm(pb)
            if nb == 0:
                continue
            best = max(best, float((pa * pb).sum() / (na * nb)))
    return best


@dataclass
class Component:
    x0: int
    y0: int
    x1: int  # exclusive
    y1: int  # exclusive
    patch: np.ndarray = field(repr=False)  # greyscale ink, 0..1

    @property
    def width(self) -> int:
        return self.x1 - self.x0

    @property
    def height(self) -> int:
        return self.y1 - self.y0


def components(
    mask: np.ndarray, gray: np.ndarray | None = None, min_pixels: int = 2
) -> list[Component]:
    """Connected components of `mask`, carrying their greyscale ink."""
    if gray is None:
        gray = mask.astype(np.float32)
    lab, n = ndimage.label(mask, structure=np.ones((3, 3), dtype=int))
    out: list[Component] = []
    for i, sl in enumerate(ndimage.find_objects(lab), start=1):
        if sl is None:
            continue
        sub = lab[sl] == i
        if sub.sum() < min_pixels:
            continue
        patch = np.where(sub, gray[sl], 0.0).astype(np.float32)
        out.append(
            Component(x0=sl[1].start, y0=sl[0].start, x1=sl[1].stop, y1=sl[0].stop, patch=patch)
        )
    return sorted(out, key=lambda c: (c.y0, c.x0))


def classify(comp: Component, alphabet: str = DIGITS) -> tuple[str, float]:
    """Decide which character a blob of ink is.

    There is no model and no OCR binary here. Every candidate character is
    rendered from the fonts matplotlib itself ships, at the pixel height of
    the blob we are looking at, and compared by normalised cross-correlation.
    The best-scoring render wins. That works because these figures were drawn
    with matplotlib, so the shapes on the page and the shapes we render come
    from the same outlines.

    Rendering only at nearby heights, and skipping any candidate whose width
    is wildly different, is what keeps this fast enough to run on every glyph
    of 1,545 figures.

    Returns the character and its score. The score matters as much as the
    character: callers use it to decide whether to trust a reading, and at
    twelve pixels a 0 and an O score almost identically — which is why the
    number patterns upstream carry a fuzzy digit class rather than relying
    on this to separate them.
    """
    if not (4 <= comp.height <= MAX_GLYPH_HEIGHT) or comp.width > 4 * MAX_GLYPH_HEIGHT:
        return "", 0.0
    a = comp.patch
    best_ch, best_score = "", -1.0
    for _name, bank in _banks_for_height(comp.height, alphabet):
        for ch, g in bank:
            if abs(g.shape[0] - a.shape[0]) > 2:
                continue
            if abs(g.shape[1] - a.shape[1]) > max(2, 0.35 * a.shape[1]):
                continue
            s = _ncc(a, g)
            if s > best_score:
                best_ch, best_score = ch, s
    return best_ch, best_score


def group_lines(comps: list[Component], tol: float = 0.4) -> list[list[Component]]:
    """Group components into text lines by vertical overlap."""
    lines: list[list[Component]] = []
    for c in sorted(comps, key=lambda c: (c.y0, c.x0)):
        centre = (c.y0 + c.y1) / 2
        placed = False
        for ln in lines:
            top = min(d.y0 for d in ln)
            bot = max(d.y1 for d in ln)
            if top - tol * c.height <= centre <= bot + tol * c.height:
                ln.append(c)
                placed = True
                break
        if not placed:
            lines.append([c])
    return [sorted(ln, key=lambda c: c.x0) for ln in lines]


def _split_merged(comps: list[Component]) -> list[Component]:
    """Adjacent glyphs often touch at small sizes and arrive as one blob.

    Digits in these figures are near enough the same width, so a component
    much wider than its neighbours is cut into that many equal slices.
    """
    tall = [c for c in comps if c.height >= 0.7 * max(d.height for d in comps)]
    if len(tall) < 2:
        return comps
    unit = float(np.median([c.width for c in tall]))
    if unit < 2:
        return comps
    out: list[Component] = []
    for c in comps:
        n = int(round(c.width / unit))
        if n < 2 or c.height < 0.7 * max(d.height for d in comps) or c.width < 1.6 * unit:
            out.append(c)
            continue
        step = c.width / n
        for k in range(n):
            a = int(round(k * step))
            b = int(round((k + 1) * step))
            if b - a < 1:
                continue
            out.append(
                Component(
                    x0=c.x0 + a, y0=c.y0, x1=c.x0 + b, y1=c.y1, patch=c.patch[:, a:b]
                )
            )
    return out


def read_line(comps: list[Component], alphabet: str = DIGITS) -> tuple[str, float]:
    """Turn one line of components into text, inserting spaces at wide gaps."""
    if not comps:
        return "", 0.0
    # Only split touching glyphs when every candidate character is the same
    # width, which is true of digits and not of a line of prose.
    if set(alphabet) <= set(DIGITS):
        comps = _split_merged(sorted(comps, key=lambda c: c.x0))
    comps = sorted(comps, key=lambda c: c.x0)
    ref = max(c.height for c in comps)
    baseline = max(c.y1 for c in comps)
    text: list[str] = []
    scores: list[float] = []
    prev_end = comps[0].x0
    for c in comps:
        if c.x0 - prev_end > 0.45 * ref:
            text.append(" ")
        prev_end = c.x1
        if c.height <= max(3, 0.3 * ref):
            # a small blob low down is a full stop; a wide one half way up is
            # a hyphen, which is how these figures write a negative polarity
            if c.width <= max(4, 0.4 * ref) and baseline - c.y1 <= 0.2 * ref:
                text.append(".")
                scores.append(1.0)
            elif c.width >= 1.2 * c.height and baseline - c.y1 >= 0.25 * ref:
                text.append("-")
                scores.append(1.0)
            continue
        ch, sc = classify(c, alphabet)
        if ch:
            text.append(ch)
            scores.append(sc)
    return "".join(text), float(np.mean(scores)) if scores else 0.0


def split_tokens(line: list[Component]) -> list[list[Component]]:
    """Split a line of components into whitespace-separated tokens."""
    if not line:
        return []
    ref = max(c.height for c in line)
    tokens: list[list[Component]] = [[]]
    prev_end = None
    for c in sorted(line, key=lambda c: c.x0):
        if prev_end is not None and c.x0 - prev_end > 0.45 * ref:
            tokens.append([])
        tokens[-1].append(c)
        prev_end = c.x1
    return [t for t in tokens if t]


def read_region(
    mask: np.ndarray, gray: np.ndarray | None = None, alphabet: str = DIGITS
) -> list[tuple[str, float, tuple[int, int, int, int]]]:
    """Read every text line in a region. Returns (text, score, bbox)."""
    out = []
    for ln in group_lines(components(mask, gray)):
        text, score = read_line(ln, alphabet)
        bbox = (
            min(c.x0 for c in ln),
            min(c.y0 for c in ln),
            max(c.x1 for c in ln),
            max(c.y1 for c in ln),
        )
        out.append((text, score, bbox))
    return out
