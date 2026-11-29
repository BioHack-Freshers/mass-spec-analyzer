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
    """Find the vertical bars standing on the baseline — the peaks themselves.

    Walk up from the baseline row in every column and measure how far the ink
    goes. A column with no ink on the baseline is not part of a peak, so it is
    skipped; what remains are runs of neighbouring inked columns, one run per
    drawn bar.

    Three kinds of run are furniture rather than signal and are thrown out: a
    run that reaches nearly the full height of the panel (an axis spine), a run
    wider than fourteen pixels (a filled block, not a line), and one pressed
    against the left or right edge, where a spine and a real peak cannot be
    told apart.

    The x of a peak is the ink-weighted centre of its run, not the middle
    column, which places a two-pixel-wide bar to within half a pixel. At the
    scale these figures are drawn, half a pixel is a few hundredths of a
    mass unit, so it is worth having.
    """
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

# How much more a printed label is worth than a tick mark when the two
# are fitted together. The labels are exact; the ticks only span the page.
LABEL_WEIGHT = 20.0


def _parse_float(text: str) -> float | None:
    """Annotations are printed to at least two decimals; anything else is
    stray text (axis titles, instrument headers) and must not become a peak.

    A decimal point is a two-pixel dot and the first thing JPEG loses. When
    the digits alone look like a four-decimal mass, put the point back: a
    label is worth far more than the risk, because these printed values are
    what the axis is recalibrated against.
    """
    text = text.strip().replace(" ", "")
    if ANNOTATION.match(text):
        try:
            return float(text)
        except ValueError:
            return None
    digits = "".join(ch for ch in text if ch.isdigit())
    if digits != text or not 5 <= len(digits) <= 8:
        return None
    for decimals in (4, 3):
        if len(digits) <= decimals:
            continue
        v = float(digits[:-decimals] + "." + digits[-decimals:])
        if 10.0 <= v <= 5000.0:
            return v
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
    stems: list[Stem],
    annotations: list[tuple[float, float]],
    axis: XAxis,
    width: float = 0.0,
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

    # The printed labels are exact and the tick calibration is not, so the
    # labels should set the axis. But most figures label only their two or
    # three tallest peaks, which cluster, and a line through two nearby
    # points is accurate between them and increasingly wrong away from them:
    # fitting the slope on such a pair moved the low end of the scale by a
    # third of a mass unit and lost peaks we had read correctly. Fitting on
    # the ticks alone instead lost far more, because the tick calibration
    # carries most of a mass unit of error at the ninetieth percentile.
    #
    # So fit both together and let the labels outweigh the ticks twenty to
    # one. The labels then dominate the answer, while the ticks hold the
    # slope over the whole width, which is the part the labels cannot speak
    # for.
    if pairs:
        px = np.array([stems[i].x for i, _ in pairs], dtype=float)
        pv = np.array([v for _, v in pairs], dtype=float)
        if len(px) >= 3:
            resid = np.abs(axis.mz(px) - pv)
            keep = resid <= max(2.0, 3.0 * float(np.median(resid)) + 1e-6)
            if keep.sum() >= 2:
                px, pv = px[keep], pv[keep]

        tx = np.array([float(t[0]) for t in axis.ticks], dtype=float)
        tv = np.array([float(t[1]) for t in axis.ticks], dtype=float)
        a = b = None
        if len(tx) >= 2 and np.ptp(tx) > 5:
            xs = np.concatenate([tx, px])
            ys = np.concatenate([tv, pv])
            w = np.concatenate([np.ones(len(tx)), np.full(len(px), LABEL_WEIGHT)])
            a, b = np.polyfit(xs, ys, 1, w=np.sqrt(w))
        elif len(px) >= 2 and np.ptp(px) >= 0.4 * width:
            a, b = np.polyfit(px, pv, 1)
        else:
            # nothing to pin the slope with: keep it and correct the offset,
            # which cannot distort the scale
            shift = float(np.median(pv - axis.mz(px)))
            if abs(shift) <= max(5.0, 10.0 * abs(axis.slope)):
                a, b = axis.slope, axis.intercept + shift
        if a is not None:
            axis = XAxis(slope=float(a), intercept=float(b), ticks=axis.ticks,
                         n_inliers=axis.n_inliers)
    return dict(pairs), axis, residuals


def axis_from_labels(r: Raster, panel: Panel) -> XAxis | None:
    """An axis fitted on the printed peak labels alone.

    The ordinary calibration comes from the x-axis tick values, and when it
    cannot be fitted -- an open frame whose ticks point inward, a rule drawn
    thin enough to break up, tick labels that will not read -- the panel
    otherwise yields nothing at all, however many peaks it draws. But a
    figure that prints masses above its peaks has said where those peaks
    are, and each label sits over its own stem, so the labels can carry the
    calibration by themselves.

    Weaker than the usual route and used only in its absence: the labels
    cluster around the tallest peaks, so the slope they pin down is a local
    one. Two labels at least, far enough apart to define a slope, rising
    left to right, and the extrapolation kept honest by the caller, which
    records that the panel was read this way and does not count these
    labels towards the measured calibration error.
    """
    if not stems_and_labels_possible(panel):
        return None
    return fit_axis_to_labels(
        [s.x for s in find_stems(r, panel)], read_annotations(r, panel), panel
    )


def fit_axis_to_labels(
    stem_xs: list[float],
    annotations: list[tuple[float, float]],
    panel: Panel,
) -> XAxis | None:
    """The fit itself, separated from the image so it can be tested."""
    if len(stem_xs) < 2 or len(annotations) < 2:
        return None
    width = float(panel.right - panel.left + 1)
    sx = np.array(sorted(float(x) for x in stem_xs), dtype=float)

    best: dict[int, tuple[float, float]] = {}
    for cx, value in annotations:
        j = int(np.argmin(np.abs(sx - cx)))
        gap = abs(sx[j] - cx)
        if gap > max(10.0, 0.02 * width):
            continue
        if j not in best or gap < best[j][0]:
            best[j] = (gap, value)
    if len(best) < 2:
        return None

    px = np.array([sx[j] for j in sorted(best)], dtype=float)
    pv = np.array([best[j][1] for j in sorted(best)], dtype=float)
    order = np.argsort(px)
    px, pv = px[order], pv[order]

    # Not every number read near a trace is a peak label: a precursor
    # printed in the corner, an intensity scale, a stray mark. With no ticks
    # to check them against, the labels have to agree among themselves, so
    # every pair of them proposes a line and the line the most labels sit on
    # wins. Three agreeing labels at least, because two always agree.
    if len(px) == 2:
        candidates = [(0, 1)]
        need = 2
    else:
        candidates = [
            (i, j) for i in range(len(px)) for j in range(i + 1, len(px))
        ]
        need = 3

    best_fit = None
    for i, j in candidates:
        if px[j] - px[i] < 0.25 * width or pv[j] <= pv[i]:
            continue
        a = (pv[j] - pv[i]) / (px[j] - px[i])
        b = pv[i] - a * px[i]
        if a <= 0 or b + a * panel.left < -20 or b + a * panel.right > 5000:
            continue
        resid = np.abs(pv - (a * px + b))
        keep = resid <= max(1.0, 3.0 * a)  # three pixels' worth of mass
        n = int(keep.sum())
        span = float(np.ptp(px[keep])) if n else 0.0
        if n < need or span < 0.25 * width:
            continue
        if best_fit is None or (n, span) > (best_fit[0], best_fit[1]):
            best_fit = (n, span, keep)
    if best_fit is None:
        return None
    keep = best_fit[2]
    a, b = np.polyfit(px[keep], pv[keep], 1)
    if a <= 0:
        return None
    return XAxis(
        slope=float(a), intercept=float(b), ticks=[], n_inliers=int(keep.sum())
    )


def stems_and_labels_possible(panel: Panel) -> bool:
    return panel.right > panel.left + 20 and panel.baseline > panel.top + 20


def extract_peaks(
    r: Raster, panel: Panel, axis: XAxis, min_rel: float = 0.004
) -> tuple[list[Peak], XAxis, list[float]]:
    """Turn one panel of a figure into a peak list.

    The order matters. Find the bars first, then read any masses printed above
    them, then hand both to `assign`, which works out which label belongs to
    which bar and — this is the important part — refits the axis on those
    labels. A printed mass is exact to four decimals, while a tick label is a
    round number at the end of a long extrapolation, so once a few labels are
    tied to their bars they make a far better ruler than the ticks did. Every
    unlabelled peak in the panel gets sharper as a result.

    Intensity is the bar's height as a fraction of the tallest bar, because
    the y-axis of these figures is relative abundance and the tallest peak is
    the 100% one by construction.

    Peaks below `min_rel` of full height are dropped as noise unless they
    carry a printed label, in which case the figure itself is saying the peak
    is worth naming and we keep it.

    Returns the peaks, the refitted axis, and the label residuals, which the
    caller uses to judge how well the calibration actually fits.
    """
    stems = find_stems(r, panel)
    if not stems:
        return [], axis, []
    annotations = read_annotations(r, panel)
    labelled, axis, residuals = assign(
        stems, annotations, axis, width=float(panel.right - panel.left + 1)
    )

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
