"""Find the plot furniture in a spectrum figure.

A figure is one or more stacked panels. Each panel has a baseline (the
horizontal rule the peak stems stand on) and, somewhere on the figure, a
set of x-axis tick marks we can calibrate m/z against. Stacked panels
share the bottom panel's x axis.

Nothing here knows what a mass spectrum is; it is pure geometry.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .raster import Raster, group_consecutive, longest_run, run_spans


@dataclass
class Panel:
    top: int  # first row inside the plotting area
    baseline: int  # row the stems stand on
    left: int  # first column inside the plotting area
    right: int  # last column inside the plotting area
    letter_box: tuple[int, int, int, int] | None = None


@dataclass
class Layout:
    panels: list[Panel]
    xticks: list[int] = field(default_factory=list)  # pixel columns of x tick marks
    tick_row: int | None = None  # the baseline the ticks hang off


def _row_band(b: np.ndarray, y: int) -> np.ndarray:
    """A row widened to its immediate neighbours.

    A drawn rule is one pixel tall, so a page rotated by even a twentieth of
    a degree lets it drift between rows: across 1,500 pixels it steps down
    once or twice, and a search for one unbroken run finds only the
    fragments. Deskewing cannot fix a tilt that small reliably, so we stop
    insisting the ink sit in a single row and accept it anywhere in three.
    """
    lo, hi = max(0, y - 1), min(b.shape[0], y + 2)
    return b[lo:hi].any(axis=0)


def _horizontal_rules(r: Raster, frac: float = 0.5) -> list[int]:
    b = r.mask()
    need = frac * r.width
    rows = [y for y in range(r.height) if longest_run(_row_band(b, y)) >= need]
    return [int(np.mean(g)) for g in group_consecutive(rows, gap=3)]


def _vertical_rules(r: Raster, top: int, bottom: int, frac: float = 0.9) -> list[int]:
    b = r.mask()[top : bottom + 1]
    if b.shape[0] < 5:
        return []
    need = frac * b.shape[0]
    cols = [x for x in range(r.width) if longest_run(b[:, x]) >= need]
    return [int(np.mean(g)) for g in group_consecutive(cols, gap=3)]


def _looks_like_baseline(r: Raster, y: int, min_stems: int = 3) -> bool:
    """True if several separate stems stand on this rule."""
    if y - 8 < 0:
        return False
    b = r.mask()
    band = b[y - 8 : y - 1]  # a few rows above the rule, not touching it
    cols = band.all(axis=0)  # ink present through the whole band
    spans = [s for s in run_spans(cols) if s[1] - s[0] <= 12]
    return len(spans) >= min_stems


def _uniform_subset(xs: list[int], tol: float = 2.5) -> list[int]:
    """The largest evenly spaced subset. Tick marks are regular; the stray
    short stem that looks like one is not."""
    if len(xs) < 3:
        return xs
    best: list[int] = []
    for i in range(len(xs)):
        for j in range(i + 1, len(xs)):
            step = xs[j] - xs[i]
            if step <= 2:
                continue
            keep = [x for x in xs if abs(((x - xs[i]) % step)) <= tol
                    or abs(((x - xs[i]) % step) - step) <= tol]
            if len(keep) > len(best):
                best = keep
    return best or xs


def _outward_ticks(r: Raster, baseline: int, left: int, right: int) -> list[int]:
    b = r.mask()
    lo, hi = baseline + 2, min(baseline + 8, r.height)
    if hi - lo < 3:
        return []
    band = b[lo:hi, left : right + 1]
    cols = band.sum(axis=0) >= band.shape[0] - 1
    spans = [s for s in run_spans(cols) if s[1] - s[0] <= 8]
    return [left + (a + b_ - 1) // 2 for a, b_ in spans]


def _inward_ticks(r: Raster, baseline: int, left: int, right: int) -> list[int]:
    """Some styles point their ticks into the plot. A tick is short; a peak
    standing in the same place is not, so we require clear space above."""
    b = r.mask()
    lo, hi = max(0, baseline - 7), max(0, baseline - 1)
    if hi - lo < 3:
        return []
    band = b[lo:hi, left : right + 1]
    cols = band.sum(axis=0) >= band.shape[0] - 1
    clear_row = max(0, baseline - 14)
    clear = ~b[clear_row, left : right + 1]
    cols = cols & clear
    spans = [s for s in run_spans(cols) if s[1] - s[0] <= 8]
    return [left + (a + b_ - 1) // 2 for a, b_ in spans]


def _tick_columns(r: Raster, baseline: int, left: int, right: int) -> list[int]:
    out = _uniform_subset(_outward_ticks(r, baseline, left, right))
    if len(out) >= 3:
        return out
    return _uniform_subset(_inward_ticks(r, baseline, left, right))


def _panel_extent(r: Raster, top: int, base: int) -> tuple[int, int]:
    """How far the plotting area reaches left and right.

    Prefer the baseline itself: the x-axis rule spans exactly the plot, so
    its longest unbroken run of ink *is* the panel's width.

    Vertical rules are only a fallback. Some styles draw a long thin leader
    line from a peak label down to its peak, and such a line is easily tall
    enough to pass for a box edge — which collapsed the panel to a narrow
    strip, pushed the tick labels outside it, and lost the whole spectrum.
    A leader line cannot be mistaken for the baseline, because it is
    vertical and the baseline is horizontal.
    """
    spans = [
        s for s in run_spans(_row_band(r.mask(), base)) if s[1] - s[0] >= 0.5 * r.width
    ]
    if spans:
        a, b = max(spans, key=lambda s: s[1] - s[0])
        return int(a), int(b) - 1

    spines = _vertical_rules(r, top, base)
    if len(spines) >= 2:
        # Keep the widest pair, not the outermost, so one stray tall line
        # between them cannot narrow the panel.
        return spines[0] + 1, spines[-1] - 1
    if len(spines) == 1:
        return spines[0] + 1, r.width - 1
    return 0, r.width - 1


def analyse(r: Raster) -> Layout:
    rules = _horizontal_rules(r)
    baselines = [y for y in rules if _looks_like_baseline(r, y)]
    if not baselines:
        # fall back: the lowest long rule in the figure
        baselines = rules[-1:] if rules else [r.height - 1]

    panels: list[Panel] = []
    for i, base in enumerate(baselines):
        above = [y for y in rules if y < base - 20]
        prev_base = baselines[i - 1] if i else -1
        above = [y for y in above if y > prev_base]
        top = (above[-1] + 1) if above else (prev_base + 1 if prev_base >= 0 else 0)
        left, right = _panel_extent(r, top, base)
        panels.append(Panel(top=top, baseline=base, left=left, right=right))

    # x ticks: whichever panel has them (usually the bottom one)
    xticks: list[int] = []
    tick_row: int | None = None
    for p in reversed(panels):
        t = _tick_columns(r, p.baseline, max(0, p.left - 40), min(r.width - 1, p.right + 40))
        if len(t) >= 3:
            xticks, tick_row = t, p.baseline
            break
    return Layout(panels=panels, xticks=xticks, tick_row=tick_row)
