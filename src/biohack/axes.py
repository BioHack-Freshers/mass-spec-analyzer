"""Turn x tick marks and their printed labels into a pixel -> m/z map.

OCR on a 12-pixel-tall digit occasionally slips (3 and 8 look alike after
JPEG). We do not need to be right about every label: tick values are an
arithmetic progression, so we fit the line that the largest set of labels
agrees on and throw the rest away.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import glyphs
from .layout import Layout
from .raster import Raster

DIGITS = "0123456789."


@dataclass
class XAxis:
    slope: float  # m/z per pixel
    intercept: float  # m/z at pixel 0
    ticks: list[tuple[int, float]]
    n_inliers: int

    def mz(self, pixel: float | np.ndarray):
        return self.slope * pixel + self.intercept


def _read_tick_labels(r: Raster, L: Layout) -> list[tuple[int, float]]:
    if L.tick_row is None or not L.xticks:
        return []
    y0 = L.tick_row + 6
    y1 = min(r.height, L.tick_row + 90)
    mask = r.mask()[y0:y1]
    gray = r.dark[y0:y1].astype('float32') / 255.0
    comps = glyphs.components(mask, gray)
    if not comps:
        return []
    lines = glyphs.group_lines(comps, tol=0.4)
    # the tick labels are the first line of real text below the ticks,
    # skipping the tick marks themselves (tall and thin, right at the top)
    best = None
    for ln in sorted(lines, key=lambda l: min(c.y0 for c in l)):
        heights = [c.height for c in ln]
        if len(ln) < 2 or max(heights) < 5:
            continue
        if min(c.y0 for c in ln) < 4:  # still inside the tick marks
            continue
        best = ln
        break
    if best is None:
        return []

    out: list[tuple[int, float]] = []
    ref = max(c.height for c in best)
    token: list = []

    def flush():
        if not token:
            return
        text, _ = glyphs.read_line(token, alphabet=DIGITS)
        text = text.replace(" ", "")
        try:
            value = float(text)
        except ValueError:
            return
        centre = (min(c.x0 for c in token) + max(c.x1 for c in token)) / 2
        out.append((int(round(centre)), value))

    prev_end = None
    for c in sorted(best, key=lambda c: c.x0):
        if prev_end is not None and c.x0 - prev_end > 0.45 * ref:
            flush()
            token = []
        token.append(c)
        prev_end = c.x1
    flush()
    return out


def _consensus_fit(points: list[tuple[int, float]], tol_frac: float = 0.01):
    """Fit value = a*pixel + b, keeping the largest mutually consistent set."""
    if len(points) < 2:
        return None
    span = max(v for _, v in points) - min(v for _, v in points)
    tol = max(tol_frac * span, 1e-6)
    best_inliers: list[tuple[int, float]] = []
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            (p1, v1), (p2, v2) = points[i], points[j]
            if p1 == p2:
                continue
            a = (v2 - v1) / (p2 - p1)
            if a <= 0:
                continue
            b = v1 - a * p1
            inliers = [(p, v) for p, v in points if abs(a * p + b - v) <= tol]
            if len(inliers) > len(best_inliers):
                best_inliers = inliers
    if len(best_inliers) < 2:
        return None
    ps = np.array([p for p, _ in best_inliers], dtype=float)
    vs = np.array([v for _, v in best_inliers], dtype=float)
    a, b = np.polyfit(ps, vs, 1)
    return float(a), float(b), best_inliers


def calibrate_x(r: Raster, L: Layout) -> XAxis | None:
    """Work out the straight line that turns a pixel column into an m/z.

    Two steps, and the second is the one that saves us.

    First, each tick label is snapped to its nearest tick mark. The centre of
    a piece of text is a soft thing — "1000" is wider than "100" and drifts
    from the tick it belongs to — whereas a tick mark is a hard line drawn at
    the exact position. Snapping only happens when a tick is close enough to
    be plausibly the right one.

    Second, the fit is a consensus rather than a least-squares line through
    everything. Tick values go up in equal steps, so the correct labels all
    agree on one line and a misread never does: read "800" where the figure
    says "300" and that point simply will not join the others. `_consensus_fit`
    keeps the largest mutually agreeing set and discards the rest, so a single
    bad glyph cannot bend the whole scale — which, before we did this, is
    exactly how a spectrum ended up with every peak at the wrong mass.

    Returns None when fewer than two labels could be read, because one point
    does not define a line and a guessed axis is worse than no axis.
    """
    labels = _read_tick_labels(r, L)
    if len(labels) < 2:
        return None
    # snap each label to its nearest tick mark, which is more precise than
    # the centre of the text
    snapped = []
    for cx, value in labels:
        if L.xticks:
            tick = min(L.xticks, key=lambda t: abs(t - cx))
            if abs(tick - cx) <= 0.08 * r.width:
                cx = tick
        snapped.append((cx, value))
    fit = _consensus_fit(snapped)
    if fit is None:
        return None
    a, b, inliers = fit
    return XAxis(slope=a, intercept=b, ticks=inliers, n_inliers=len(inliers))
