"""Conservative, experimental baseline-only recovery in original pixel coordinates.

This module targets one upright or slightly rotated stick-spectrum panel. It
never selects a spectral peak as a vertical axis. It does not prove that an
image is a spectrum or that its intensity scale is linear. Callers must review
candidates before asking for normalised intensities.
"""
from __future__ import annotations

import numpy as np


def detect_baseline(mask: np.ndarray, *, max_angle: float = 6.0,
                    angle_step: float = 0.25) -> dict:
    """Find a long uninterrupted horizontal line, without requiring a y-axis.

    A single-panel assumption is required. Multiple comparably strong horizontal
    lines are rejected as potentially stacked panels or gridlines. Rotation is
    estimated from the baseline and an orthogonal vertical direction is assumed;
    shear cannot be inferred without further evidence.
    """
    if mask.ndim != 2 or not mask.size or not np.all((mask == 0) | (mask == 1)):
        raise ValueError('expected a nonempty two-dimensional binary matrix')
    if not 0 < max_angle < 30 or not 0 < angle_step <= max_angle:
        raise ValueError('invalid angle search parameters')
    height, width = mask.shape
    yy, xx = np.nonzero(mask)
    if len(xx) < max(20, width // 4):
        raise ValueError('insufficient foreground for baseline detection')
    if len(xx) > 250_000:
        ix = np.linspace(0, len(xx) - 1, 250_000, dtype=int)
        sx, sy = xx[ix], yy[ix]
    else:
        sx, sy = xx, yy
    best_count, best_angle, best_bin = 0, 0.0, 0
    for angle in np.arange(-max_angle, max_angle + angle_step / 2, angle_step):
        radians = np.deg2rad(angle)
        bins = np.rint(-np.sin(radians) * sx + np.cos(radians) * sy).astype(int)
        minimum = bins.min()
        counts = np.bincount(bins - minimum)
        idx = int(np.argmax(counts))
        if counts[idx] > best_count:
            best_count, best_angle, best_bin = int(counts[idx]), float(angle), int(idx + minimum)
    if best_count < max(20, int(width * .20)):
        raise ValueError('horizontal baseline could not be detected')
    radians = np.deg2rad(best_angle)
    c, s = np.cos(radians), np.sin(radians)
    xcorr = c * xx + s * yy
    ycorr = -s * xx + c * yy
    # Reject a second long parallel line at least 10% of image height apart.
    bins = np.rint(ycorr).astype(int)
    offset = bins.min()
    counts = np.bincount(bins - offset)
    eligible = np.where(counts >= max(width * .25, best_count * .7))[0] + offset
    if np.any(np.abs(eligible - best_bin) > max(10, height * .10)):
        raise ValueError('multiple strong horizontal lines: baseline is ambiguous')
    near = np.abs(ycorr - best_bin) <= 1.25
    bins_x = np.unique(np.rint(xcorr[near]).astype(int))
    if not len(bins_x):
        raise ValueError('baseline extent could not be estimated')
    split = np.flatnonzero(np.diff(bins_x) > max(4, int(width * .012))) + 1
    segments = np.split(bins_x, split)
    longest = max(segments, key=lambda a: a[-1] - a[0])
    if longest[-1] - longest[0] < width * .25:
        raise ValueError('baseline is too short or interrupted to estimate bounds safely')
    return {'angle_degrees': best_angle, 'cos': float(c), 'sin': float(s),
            'baseline_y': float(best_bin), 'left': int(longest[0]),
            'right': int(longest[-1]), 'support': best_count,
            'warnings': ['vertical axis not used', 'vertical direction assumed perpendicular to baseline',
                         'validate panel, axis and intensity scale before interpretation']}


def baseline_candidates(mask: np.ndarray, baseline: dict, *, min_height: int = 4,
                        max_gap: int = 2, min_continuity: float = .8) -> list[dict]:
    """Extract baseline-connected vertical candidates using transformed coordinates.

    Discretisation is used only for candidate association; peak positions and
    heights are taken from the unrounded transformed source coordinates. This
    does not remove text, gridlines or classify colours.
    """
    if min_height < 1 or max_gap < 0 or not 0 < min_continuity <= 1:
        raise ValueError('invalid candidate detection parameters')
    y, x = np.nonzero(mask)
    c, s = baseline['cos'], baseline['sin']
    xc = c*x + s*y; yc = -s*x + c*y
    # A rotated one-pixel line straddles neighbouring columns after coordinate
    # correction. Associate each source point with nearby bins without changing
    # its floating-point coordinates used for the height measurement.
    xi0 = np.floor(xc).astype(int)
    xi = np.concatenate((xi0, xi0 + 1))
    source = np.tile(np.arange(len(x)), 2)
    nearby = np.abs(xc[source] - xi) <= 1.0
    xi, source = xi[nearby], source[nearby]
    yi = np.rint(yc[source]).astype(int)
    base = baseline['baseline_y']; by = int(round(base))
    left, right = int(baseline['left']), int(baseline['right'])
    # Only use coordinates within the detected baseline and above it.
    valid = (xi > left + 2) & (xi < right - 2) & (yi < by)
    inds = np.flatnonzero(valid)
    if not len(inds):
        return []
    sort = inds[np.lexsort((yi[inds], xi[inds]))]
    unique, starts = np.unique(xi[sort], return_index=True)
    ends = np.r_[starts[1:], len(sort)]
    column_candidates = []
    for xbin, start, end in zip(unique, starts, ends):
        indices = sort[start:end]
        ys = yi[indices]
        gap = by - int(ys[-1]) - 1
        if gap > max_gap:
            continue
        lowest = len(ys) - 1
        while lowest > 0 and ys[lowest] - ys[lowest - 1] <= max_gap + 1:
            lowest -= 1
        sequence = indices[lowest:]
        top_index = source[sequence[np.argmin(yc[source[sequence]])]]
        height = base - float(yc[top_index])
        continuity = len(np.unique(ys[lowest:])) / max(1, int(round(height)))
        if height >= min_height and continuity >= min_continuity:
            column_candidates.append((int(xbin), top_index, min(1., continuity)))
    groups = []
    for entry in column_candidates:
        if not groups or entry[0] != groups[-1][-1][0] + 1:
            groups.append([])
        groups[-1].append(entry)
    result = []
    for group in groups:
        top = min(group, key=lambda p: yc[p[1]])
        center = (group[0][0] + group[-1][0]) / 2
        tip_x, tip_y = float(x[top[1]]), float(y[top[1]])
        corrected_tip_y = float(yc[top[1]])
        result.append({'corrected_x': center, 'corrected_tip_y': corrected_tip_y,
                       'corrected_baseline_y': base, 'height_pixels': base - corrected_tip_y,
                       'width_pixels': group[-1][0] - group[0][0] + 1,
                       'original_tip_x': tip_x, 'original_tip_y': tip_y,
                       'original_base_x': c * center - s * base,
                       'original_base_y': s * center + c * base,
                       'continuity': float(np.mean([item[2] for item in group])),
                       'classification': 'candidate', 'confidence': None})
    return result


def normalise_reviewed_peaks(peaks: list[dict], *, linear_scale_verified: bool,
                             verified_candidates: bool, untruncated_max: bool) -> list[dict]:
    """Normalise reviewed peak heights only when necessary assumptions hold."""
    if not linear_scale_verified or not verified_candidates or not untruncated_max:
        raise ValueError('intensity requires a verified linear scale, reviewed peaks and an untruncated maximum')
    heights = np.array([p['height_pixels'] for p in peaks], dtype=float)
    if not len(heights) or not np.all(np.isfinite(heights)) or np.any(heights <= 0):
        raise ValueError('positive finite peak heights are required')
    maximum = float(np.max(heights))
    return [{**peak, 'relative_intensity': 100 * peak['height_pixels'] / maximum,
             'intensity_method': 'reviewed_peak_height_normalisation'} for peak in peaks]
