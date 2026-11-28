"""Conservative local OCR recovery for linear m/z axes.

An experimental fallback, separate from the original calibration path. No
external services or image data are transmitted. A caller must supply a plot
baseline, a label crop and the original-to-corrected geometry matrix.
"""
from __future__ import annotations

import csv
import itertools
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageOps

from biohack.danylo.geometry import transform_points


def preprocessing_variants(crop: Image.Image) -> dict[str, tuple[Image.Image, int]]:
    """Produce grayscale, contrast and locally thresholded crops at 1x and 2x."""
    gray = ImageOps.grayscale(crop)
    contrast = ImageOps.autocontrast(gray, cutoff=1)
    arr = np.asarray(contrast, dtype=np.int32)
    # Box mean using integral sums; retain small decimal marks in original pixels.
    radius = 8
    padded = np.pad(arr, radius, mode='edge')
    integral = np.pad(padded, ((1, 0), (1, 0))).cumsum(axis=0).cumsum(axis=1)
    size = radius * 2 + 1
    means = (integral[size:, size:] - integral[:-size, size:] -
             integral[size:, :-size] + integral[:-size, :-size]) / size**2
    adaptive = Image.fromarray(np.where(arr < means - 8, 0, 255).astype(np.uint8))
    variants = {}
    for name, image in [('gray', gray), ('contrast', contrast), ('adaptive', adaptive)]:
        variants[name] = (image, 1)
        variants[name + '_2x'] = (image.resize((image.width * 2, image.height * 2), Image.Resampling.LANCZOS), 2)
    return variants


def find_axis_ticks(mask: np.ndarray, baseline_y: float, left: int, right: int,
                    *, baseline_slope: float = 0, depth: int = 14) -> list[tuple[float, float]]:
    """Locate downward marks adjacent to a baseline; return original (x,y).

    Tick candidates cannot be trusted without inspecting the plot. The probe
    region starts two pixels below the supplied baseline to avoid the axis.
    """
    if mask.ndim != 2 or not (0 <= left < right < mask.shape[1]) or depth < 3:
        raise ValueError('invalid mask, x bounds or tick depth')
    values = np.zeros(right-left+1, dtype=bool)
    for x in range(left, right + 1):
        y = round(baseline_y + baseline_slope * (x-left))
        # Require foreground immediately below the baseline, so detached
        # label characters farther below do not masquerade as ticks.
        y1, y2 = max(0, y+2), min(mask.shape[0], y+depth+1)
        if y2 > y1:
            probe = mask[y1:y2, x]
            values[x-left] = (np.count_nonzero(probe[:min(3, len(probe))]) >= 2)
    spans = []
    start = None
    for i, value in enumerate(np.r_[values, False]):
        if value and start is None:
            start = i
        elif not value and start is not None:
            if i-start <= max(8, depth):
                x = left+(start+i-1)/2
                spans.append((x, baseline_y+baseline_slope*(x-left)))
            start = None
    return spans


def parse_words(tsv: str, offset: tuple[int, int], scale: int) -> list[dict]:
    labels = []
    for row in csv.DictReader(tsv.splitlines(), delimiter='\t'):
        text = (row.get('text') or '').strip()
        if not re.fullmatch(r'\d+(?:\.\d+)?', text):
            continue
        try:
            conf = float(row['conf'])
            if conf < 50:
                continue
            x = offset[0] + (int(row['left'])+int(row['width'])/2)/scale
            y = offset[1] + (int(row['top'])+int(row['height'])/2)/scale
            value = float(text)
            if math.isfinite(value):
                labels.append({'label_x': x, 'label_y': y, 'mz': value, 'confidence': conf})
        except (KeyError, ValueError, TypeError):
            continue
    return labels


def match_labels_to_ticks(labels: list[dict], ticks: list[tuple[float, float]],
                          matrix: np.ndarray, max_distance: float = 25) -> list[dict]:
    """Associate each OCR word with an unambiguous nearby detected tick."""
    matched = []
    used = set()
    for label in sorted(labels, key=lambda p: p['label_x']):
        distances = sorted((abs(x-label['label_x']), i) for i, (x, _) in enumerate(ticks))
        if not distances or distances[0][0] > max_distance or distances[0][1] in used:
            continue
        if len(distances) > 1 and distances[1][0] - distances[0][0] < 2:
            continue
        distance, i = distances[0]
        x, y = ticks[i]
        corrected = transform_points(np.array([x, y]), matrix)
        matched.append({**label, 'tick_x': x, 'tick_y': y, 'x': float(corrected[0]),
                        'tick_distance': float(distance)})
        used.add(i)
    return matched


def robust_fit(points: list[dict], *, tolerance: float = .02) -> dict:
    """Robustly fit value = slope*x + intercept, disallow ambiguous fits.

    Three or more points are preferred. Two labels are accepted only with OCR
    confidence >=90 and nearby unambiguous ticks; this cannot independently
    verify scale linearity and is returned with low confidence.
    """
    points = sorted(points, key=lambda p: p['x'])
    if len(points) < 2:
        raise ValueError('not enough OCR labels matched to detected ticks')
    if len(points) == 2:
        a, b = points
        if (min(a['confidence'], b['confidence']) < 90 or
                max(a['tick_distance'], b['tick_distance']) > 8 or
                b['x'] <= a['x'] or b['mz'] <= a['mz']):
            raise ValueError('two-point calibration is not sufficiently reliable')
        slope = (b['mz']-a['mz'])/(b['x']-a['x'])
        return {'slope_mz_per_pixel': slope, 'intercept_mz': a['mz']-slope*a['x'],
                'max_residual_mz': None, 'confidence': 'low_two_point',
                'labels': points, 'x_min': a['x'], 'x_max': b['x']}
    x = np.array([p['x'] for p in points]); y = np.array([p['mz'] for p in points])
    sets = set()
    for i, j in itertools.combinations(range(len(x)), 2):
        if x[j] <= x[i] or y[j] <= y[i]: continue
        slope = (y[j]-y[i])/(x[j]-x[i]); intercept = y[i]-slope*x[i]
        tol = max(abs(y[j]-y[i])*tolerance, 0.05)
        indices = tuple(np.flatnonzero(np.abs(y-(slope*x+intercept)) <= tol))
        if len(indices) >= 3: sets.add(indices)
    if not sets:
        raise ValueError('no consistent linear calibration of tick labels')
    n = max(map(len, sets)); best = [s for s in sets if len(s) == n]
    if len(best) != 1:
        raise ValueError('ambiguous calibration: multiple label sets fit')
    ids = np.array(best[0]); xx, yy = x[ids], y[ids]
    if np.any(np.diff(xx) <= 0) or np.any(np.diff(yy) <= 0):
        raise ValueError('axis positions or numeric labels do not increase')
    slope, intercept = np.polyfit(xx, yy, 1)
    err = np.abs(yy-(slope*xx+intercept)); limit = max(np.ptp(yy)*tolerance, .05)
    if slope <= 0 or max(err) > limit:
        raise ValueError('calibration failed residual or positive slope checks')
    # A consistent scale makes numeric and tick spacings proportional, including
    # when OCR misses intermediate labels; residual checks this proportionality.
    return {'slope_mz_per_pixel': float(slope), 'intercept_mz': float(intercept),
            'max_residual_mz': float(max(err)), 'confidence': 'needs_review',
            'labels': [points[i] for i in ids], 'x_min': float(xx[0]), 'x_max': float(xx[-1])}


def recover_calibration(image: Image.Image, mask: np.ndarray, labels_box: tuple[int, int, int, int],
                        baseline_y: float, plot_left: int, plot_right: int,
                        matrix: np.ndarray, *, baseline_slope: float = 0,
                        tick_depth: int = 14, max_distance: float = 25) -> dict:
    """Try local OCR variants and return consensus tick-anchored calibration.

    The supplied baseline and plot bounds need independent validation; an OCR
    result, including a high-confidence one, is not proof of correct calibration.
    """
    exe = shutil.which('tesseract')
    if not exe: raise ValueError('Tesseract OCR is not available')
    l,t,r,b = labels_box
    if not (0 <= l < r <= image.width and 0 <= t < b <= image.height):
        raise ValueError('invalid OCR crop')
    if mask.shape != (image.height, image.width):
        raise ValueError('image and mask dimensions differ')
    ticks = find_axis_ticks(mask, baseline_y, plot_left, plot_right,
                            baseline_slope=baseline_slope, depth=tick_depth)
    if len(ticks) < 2: raise ValueError('fewer than two detected axis ticks')
    fits = []
    cache = Path('cache'); cache.mkdir(mode=0o700, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as folder:
        for name, (variant, scale) in preprocessing_variants(image.crop(labels_box)).items():
            path = Path(folder) / (name + '.png'); variant.save(path)
            run = subprocess.run([exe, str(path), 'stdout', '--psm', '6', '-c',
                                  'tessedit_char_whitelist=0123456789.', 'tsv'],
                                 capture_output=True, text=True, check=True)
            labels = parse_words(run.stdout, (l, t), scale)
            matched = match_labels_to_ticks(labels, ticks, matrix, max_distance)
            try:
                fit = robust_fit(matched)
            except ValueError:
                continue
            fit['preprocessing'] = name
            fits.append(fit)
    if not fits: raise ValueError('no reliable OCR calibration from any preprocessing variant')
    # Different preprocessing passes must not disagree materially.
    reference = max(fits, key=lambda f: (len(f['labels']), -float(f['max_residual_mz'] or 0)))
    for other in fits:
        midpoint = (reference['x_min'] + reference['x_max'])/2
        delta = abs((other['slope_mz_per_pixel']*midpoint+other['intercept_mz'])-
                    (reference['slope_mz_per_pixel']*midpoint+reference['intercept_mz']))
        span = abs(reference['slope_mz_per_pixel']*(reference['x_max']-reference['x_min']))
        if delta > max(span*.02, .1):
            raise ValueError('OCR variants disagree on calibration')
    reference['successful_variants'] = [f['preprocessing'] for f in fits]
    reference['ticks'] = ticks
    return reference
