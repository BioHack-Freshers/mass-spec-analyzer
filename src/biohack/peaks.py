"""Find the peak stems in a panel and read the m/z values printed above them.

A stem is a short vertical run of ink standing on the baseline. Annotation
leader lines are drawn in light grey, well below our ink threshold, so they
do not get mistaken for signal.

The printed annotations matter more than they look: each one is an exact
m/z to four decimals. We use them twice — as the reported mass of their own
peak, and as high-precision anchors to refit the axis, which sharpens every
unlabelled peak in the same panel.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np

from . import glyphs
from .axes import XAxis
from .layout import Panel
from .raster import Raster, longest_run, run_spans

STEM_INK = 100  # darkness threshold for a real stem
STEM_MAX_WIDTH = 5  # a stem is thin; a character is not
STEM_MIN_HEIGHT = 4


@dataclass
class Stem:
    x: float  # sub-pixel centre column
    height: float  # pixels above the baseline
    width: int


@dataclass
class Peak:
    mz: float
    intensity: float  # 0..1, relative to the tallest peak in the panel
    labelled: bool


def stem_baseline(r: Raster, panel: Panel) -> int:
    """The row the stems stand on, in panel-local coordinates.

    Usually that is the bottom of the plotting area, but several styles draw
    a zero line some way above the axis frame, and one style prints a caption
    inside the panel whose letters share a bottom edge just like a row of
    stems. We look for thin, tall ink that ends on a row, and take the lowest
    row that has any, because nothing in a spectrum sits below the baseline.
    """
    ink = r.dark[panel.top : panel.baseline + 1, panel.left : panel.right + 1] > STEM_INK
    if ink.size == 0:
        return 0
    ink = ink.copy()
    # Blank out the axis rules first. Where the zero line is also the frame,
    # the stems end *on* it, so leaving it in hides every stem foot.
    width = ink.shape[1]
    for y in range(ink.shape[0]):
        if longest_run(ink[y]) >= 0.5 * width:
            ink[y] = False
    padded = np.vstack([ink, np.zeros((1, ink.shape[1]), dtype=bool)])
    ending = padded[:-1] & ~padded[1:]  # column whose vertical run stops here

    # How far up does the ink above each pixel reach? A stem is a thin column
    # several pixels tall; the bottom of a row of digits is neither, which is
    # what stops a caption being mistaken for the baseline.
    height = np.zeros(ink.shape, dtype=np.int32)
    run = np.zeros(ink.shape[1], dtype=np.int32)
    for y in range(ink.shape[0]):
        run = np.where(ink[y], run + 1, 0)
        height[y] = run

    counts = np.zeros(ink.shape[0], dtype=int)
    for y in range(ink.shape[0]):
        n = 0
        for a, b in run_spans(ending[y]):
            if b - a > STEM_MAX_WIDTH:
                continue
            if height[y, a:b].max() < STEM_MIN_HEIGHT:
                continue
            n += 1
        counts[y] = n
    # The stems all stand on the same row and nothing in the plotting area
    # sits below them, so the lowest row with a few stem feet is the floor.
    # Counting the busiest row instead would pick a long caption, whose
    # letters also share a bottom edge.
    for need in (3, 2, 1):
        good = np.flatnonzero(counts >= need)
        if len(good):
            return int(good[-1])
    return ink.shape[0] - 1


def find_stems(r: Raster, panel: Panel) -> list[Stem]:
    lo, hi = panel.left, panel.right
    base_local = stem_baseline(r, panel)
    dark = r.dark[panel.top : panel.top + base_local + 1, lo : hi + 1]
    if dark.size < 2:
        return []
    ink = dark > STEM_INK
    nrows = ink.shape[0]

    # height of the ink run that reaches the baseline row
    heights = np.zeros(ink.shape[1], dtype=float)
    for x in range(ink.shape[1]):
        col = ink[:, x]
        if not col[-1]:
            continue
        y = nrows - 1
        while y >= 0 and col[y]:
            y -= 1
        heights[x] = nrows - 1 - y

    # the axis spines run the full height of the panel; they are furniture
    full = 0.9 * (nrows - 1)
    stems: list[Stem] = []
    for a, b in run_spans(heights > 0):
        seg = heights[a:b]
        if b - a > 14:  # a solid block, not a stem (e.g. a filled axis)
            continue
        if seg.max() >= full:
            continue
        if a <= 3 or b >= ink.shape[1] - 3:  # hard against a spine
            continue
        weights = seg / seg.sum()
        centre = float(np.dot(np.arange(a, b), weights))
        stems.append(Stem(x=lo + centre, height=float(seg.max()), width=b - a))
    return stems


def _label_components(r: Raster, panel: Panel) -> list[glyphs.Component]:
    """Text inside the plot area: ink that does not reach the baseline."""
    sub = r.mask(STEM_INK)[panel.top : panel.baseline, panel.left : panel.right + 1]
    if sub.size == 0:
        return []
    gray = r.dark[panel.top : panel.baseline, panel.left : panel.right + 1].astype('float32') / 255.0
    # drop every component that touches the bottom row (those are stems)
    comps = glyphs.components(sub, gray)
    out = []
    for c in comps:
        if c.y1 >= sub.shape[0] - 1:
            continue
        if c.height > 0.6 * sub.shape[0]:
            continue
        out.append(
            glyphs.Component(
                x0=c.x0 + panel.left,
                y0=c.y0 + panel.top,
                x1=c.x1 + panel.left,
                y1=c.y1 + panel.top,
                patch=c.patch,
            )
        )
    return out


ANNOTATION = re.compile(r"^\d{1,4}\.\d{2,5}$")


def _parse_float(text: str) -> float | None:
    """Annotations are printed to at least two decimals; anything else is
    stray text (axis titles, instrument headers) and must not become a peak."""
    text = text.strip().replace(" ", "")
    if not ANNOTATION.match(text):
        return None
    try:
        return float(text)
    except ValueError:
        return None


def read_annotations(r: Raster, panel: Panel) -> list[tuple[float, float]]:
    """Return (centre_x_pixel, printed_mz) for every annotation we can read.

    Handles both upright labels and the ones printed sideways.
    """
    comps = _label_components(r, panel)
    if not comps:
        return []

    # a figure can mix the two: a horizontal label on the base peak and
    # sideways ones on the crowded part of the trace
    merged: dict[float, tuple[float, float]] = {}
    for cx, value in _read_upright(comps) + _read_sideways(r, panel, comps):
        merged.setdefault(round(value, 4), (cx, value))
    return list(merged.values())


def _read_upright(comps: list[glyphs.Component]) -> list[tuple[float, float]]:
    out = []
    for line in glyphs.group_lines(comps, tol=0.35):
        ref = max(c.height for c in line)
        token: list[glyphs.Component] = []
        prev_end = None

        def flush(token=token):
            if not token:
                return
            text, _ = glyphs.read_line(token, alphabet="0123456789.")
            v = _parse_float(text)
            if v is None or not (10.0 <= v <= 5000.0):
                return
            centre = (min(c.x0 for c in token) + max(c.x1 for c in token)) / 2
            out.append((centre, v))

        for c in sorted(line, key=lambda c: c.x0):
            if prev_end is not None and c.x0 - prev_end > 0.5 * ref:
                flush()
                token.clear()
            token.append(c)
            prev_end = c.x1
        flush()
    return out


def _read_sideways(
    r: Raster, panel: Panel, comps: list[glyphs.Component]
) -> list[tuple[float, float]]:
    """Labels printed bottom-to-top: rotate the crop and read it upright."""
    if not comps:
        return []
    sub = r.mask(STEM_INK)[panel.top : panel.baseline, panel.left : panel.right + 1]
    if sub.size == 0:
        return []
    cleaned = np.zeros(sub.shape, dtype=np.float32)
    for c in comps:
        y0 = c.y0 - panel.top
        x0 = c.x0 - panel.left
        cleaned[y0 : y0 + c.patch.shape[0], x0 : x0 + c.patch.shape[1]] = c.patch
    rot = np.rot90(cleaned, k=-1)  # clockwise: bottom-to-top text becomes upright

    out = []
    for text, _score, bbox in glyphs.read_region(rot > 0.01, rot, alphabet="0123456789."):
        for piece in text.split():
            v = _parse_float(piece)
            if v is None or not (10.0 <= v <= 5000.0):
                continue
            # in the rotated frame, y maps back to x in the original
            cy = (bbox[1] + bbox[3]) / 2
            out.append((panel.left + cy, v))
            break
    return out


def assign(
    stems: list[Stem], annotations: list[tuple[float, float]], axis: XAxis
) -> tuple[dict[int, float], XAxis, list[float]]:
    """Match printed values to stems, then refit the axis on those anchors.

    Also returns, for each matched label, how far the *tick-based* axis was
    from the mass actually printed on the figure. Those residuals are a
    direct measurement of our reading error on real data, independent of
    the eight worked-example spectra, so they are carried out for the
    accuracy report rather than thrown away here.
    """
    if not stems:
        return {}, axis, []
    xs = np.array([s.x for s in stems])
    approx = axis.mz(xs)
    tol = max(3.0 * abs(axis.slope), 0.5)

    pairs: list[tuple[int, float]] = []
    used: set[int] = set()
    for cx, value in sorted(annotations, key=lambda t: t[1]):
        d = np.abs(approx - value)
        order = np.argsort(d)
        for i in order[:4]:
            if i in used:
                continue
            if d[i] <= max(tol, 2.0):
                pairs.append((int(i), value))
                used.add(int(i))
            break

    residuals = [
        float(abs(approx[i] - value)) for i, value in pairs
    ]

    if len(pairs) >= 2:
        px = np.array([stems[i].x for i, _ in pairs])
        pv = np.array([v for _, v in pairs])
        if np.ptp(px) > 5:
            a, b = np.polyfit(px, pv, 1)
            resid = np.abs(a * px + b - pv)
            keep = resid <= max(2.0, 3 * np.median(resid) + 1e-6)
            if keep.sum() >= 2 and np.ptp(px[keep]) > 5:
                a, b = np.polyfit(px[keep], pv[keep], 1)
            axis = XAxis(slope=float(a), intercept=float(b), ticks=axis.ticks,
                         n_inliers=axis.n_inliers)
    return dict(pairs), axis, residuals


def extract_peaks(
    r: Raster, panel: Panel, axis: XAxis, min_rel: float = 0.004
) -> tuple[list[Peak], XAxis, list[float]]:
    stems = find_stems(r, panel)
    if not stems:
        return [], axis, []
    annotations = read_annotations(r, panel)
    labelled, axis, residuals = assign(stems, annotations, axis)

    tallest = max(s.height for s in stems)
    peaks: list[Peak] = []
    for i, s in enumerate(stems):
        rel = s.height / tallest if tallest else 0.0
        if rel < min_rel and i not in labelled:
            continue
        mz = labelled.get(i, float(axis.mz(s.x)))
        peaks.append(Peak(mz=mz, intensity=round(rel, 4), labelled=i in labelled))
    peaks.sort(key=lambda p: p.mz)
    return peaks, axis, residuals
