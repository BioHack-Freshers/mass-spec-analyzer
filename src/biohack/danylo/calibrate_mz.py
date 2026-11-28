"""Calibrate peak x coordinates against locally OCR'd numeric axis labels.

Requires the Tesseract command-line program. Automatically estimate the axis-label crop from peak baseline coordinates.
Accepts a peak CSV whose corrected_x values use the
same transform as --geometry. No network calls are made.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np
from PIL import Image

from biohack.danylo.geometry import transform_points


def parse_tsv(text: str, offset: tuple[int, int], matrix: np.ndarray,
              min_confidence: float = 50) -> list[dict]:
    labels = []
    for row in csv.DictReader(text.splitlines(), delimiter='\t'):
        token = (row.get('text') or '').strip()
        if not re.fullmatch(r'\d+(?:\.\d+)?', token):
            continue
        try:
            conf = float(row['conf'])
            if conf < min_confidence:
                continue
            x = offset[0] + int(row['left']) + int(row['width']) / 2
            y = offset[1] + int(row['top']) + int(row['height']) / 2
            corrected = transform_points(np.array([x, y]), matrix)
            labels.append({'x': float(corrected[0]), 'mz': float(token), 'confidence': conf,
                           'original_x': x, 'original_y': y})
        except (KeyError, ValueError):
            continue
    return labels


def fit_calibration(labels: list[dict], tolerance: float = 0.03) -> dict:
    """Find a consistent increasing linear scale; require at least 3 labels.

    The residual threshold is relative to the candidate label-value span.
    Reject ambiguous ties between equally supported but incompatible fits.
    """
    if len(labels) < 3:
        raise ValueError('need at least three confidently read numeric axis labels')
    labels = sorted(labels, key=lambda item: item['x'])
    x = np.array([p['x'] for p in labels]); y = np.array([p['mz'] for p in labels])
    fits = []
    for i, j in itertools.combinations(range(len(labels)), 2):
        if x[j] <= x[i] or y[j] <= y[i]:
            continue
        slope = (y[j] - y[i]) / (x[j] - x[i]); intercept = y[i] - slope*x[i]
        residual = np.abs(y - (slope*x + intercept))
        allowed = max(abs(y[j]-y[i]) * tolerance, 0.05)
        inliers = np.flatnonzero(residual <= allowed)
        if len(inliers) >= 3:
            fits.append((tuple(inliers), slope, intercept))
    if not fits:
        raise ValueError('numeric labels do not provide a consistent increasing linear scale')
    best_count = max(len(f[0]) for f in fits)
    best_sets = {f[0] for f in fits if len(f[0]) == best_count}
    if len(best_sets) > 1:
        raise ValueError('axis calibration is ambiguous; review the labels and crop')
    indices = np.array(next(iter(best_sets)))
    slope, intercept = np.polyfit(x[indices], y[indices], 1)
    if slope <= 0 or np.any(np.diff(y[indices]) <= 0):
        raise ValueError('axis labels are not strictly increasing')
    residual = np.abs(y[indices] - (slope*x[indices]+intercept))
    span = float(np.ptp(y[indices]))
    if np.max(residual) > max(span*tolerance, 0.05):
        raise ValueError('calibration residual is too large')
    return {'slope_mz_per_pixel': float(slope), 'intercept_mz': float(intercept),
            'max_residual_mz': float(np.max(residual)), 'labels': [labels[i] for i in indices],
            'x_min': float(x[indices].min()), 'x_max': float(x[indices].max())}


def verify_geometry_source(image: Path, geometry: dict) -> None:
    """Check that geometry belongs to image, allowing verified moved copies only."""
    if geometry.get('status') != 'estimated':
        raise ValueError('geometry was not estimated')
    digest = geometry.get('source_sha256')
    if not digest:
        raise ValueError('geometry lacks a source content digest; regenerate geometry for this image')
    hasher = hashlib.sha256()
    with image.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            hasher.update(chunk)
    if hasher.hexdigest() != digest:
        raise ValueError('geometry source does not match the supplied image; regenerate geometry for this image')


def calibrate_image(image: Path, geometry: dict, rows: list[dict],
                    labels_box: list[int] | None = None) -> dict:
    """OCR an axis crop and fit corrected-coordinate m/z; never guess a scale."""
    exe = shutil.which('tesseract')
    if not exe:
        raise ValueError('Tesseract OCR is not installed or not on PATH')
    verify_geometry_source(image, geometry)
    matrix = np.asarray(geometry['matrix'], dtype=float)
    if matrix.shape != (3, 3) or not np.isfinite(matrix).all():
        raise ValueError('invalid geometry matrix')
    Path('cache').mkdir(mode=0o700, exist_ok=True)
    with Image.open(image) as source:
        if labels_box is None:
            if not rows or 'original_base_y' not in rows[0]:
                raise ValueError('automatic label selection needs peak rows with original_base_y; provide --labels-box')
            baseline = float(np.median([float(row['original_base_y']) for row in rows]))
            margin = max(8, int(source.height * 0.025))
            labels_box = [0, max(0, int(baseline) - margin), source.width,
                          min(source.height, int(baseline) + max(35, int(source.height * 0.16)))]
        left, top, right, bottom = labels_box
        if not (0 <= left < right <= source.width and 0 <= top < bottom <= source.height):
            raise ValueError('label crop lies outside image')
        with tempfile.TemporaryDirectory(dir='cache') as tmp:
            crop = Path(tmp) / 'axis.png'
            source.convert('RGB').crop((left, top, right, bottom)).save(crop)
            run = subprocess.run([exe, str(crop), 'stdout', '--psm', '6',
                                  '-c', 'tessedit_char_whitelist=0123456789.', 'tsv'],
                                 capture_output=True, text=True, check=True)
    labels = parse_tsv(run.stdout, (left, top), matrix)
    fit = fit_calibration(labels)
    fit.update({'labels_box': labels_box, 'all_ocr_labels': labels})
    return fit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('image', type=Path)
    parser.add_argument('peaks', type=Path, help='CSV containing corrected_x')
    parser.add_argument('--geometry', type=Path, required=True, help='geometry.json for the image')
    parser.add_argument('--labels-box', nargs=4, type=int,
                        metavar=('LEFT', 'TOP', 'RIGHT', 'BOTTOM'), help='axis-label crop in original pixels')
    args = parser.parse_args()
    try:
        geometry = json.loads(args.geometry.read_text())
        with args.peaks.open(newline='', encoding='utf-8') as stream:
            reader = csv.DictReader(stream); columns = reader.fieldnames
            if not columns or 'corrected_x' not in columns:
                raise ValueError('peak CSV must include corrected_x')
            rows = list(reader)
        fit = calibrate_image(args.image, geometry, rows, args.labels_box)
        args.labels_box = fit['labels_box']
        labels = fit['all_ocr_labels']
        for row in rows:
            x = float(row['corrected_x'])
            # Extrapolation beyond labelled ticks is not silently trusted.
            row['mz'] = (f"{fit['slope_mz_per_pixel']*x+fit['intercept_mz']:.4f}"
                         if fit['x_min'] <= x <= fit['x_max'] else '')
        key = hashlib.sha256(f'{args.image.resolve()}\0{args.peaks.resolve()}\0{args.labels_box}'.encode()).hexdigest()[:12]
        folder = Path('cache/mz_calibration') / key
        folder.mkdir(parents=True, exist_ok=True, mode=0o700)
        output = folder / 'peaks_mz.csv'
        fd = os.open(output, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, 'w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=[c for c in columns if c != 'mz'] + ['mz'])
            writer.writeheader(); writer.writerows(rows)
        fit.update({'source_image': str(args.image.resolve()), 'peak_csv': str(args.peaks.resolve()),
                    'geometry': str(args.geometry.resolve()), 'labels_box': args.labels_box,
                    'all_ocr_labels': labels})
        fd = os.open(folder / 'calibration.json', os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            json.dump(fit, stream, indent=2)
        print(f'Calibrated peaks: {output.resolve()}')
        print(f"Labels used: {len(fit['labels'])}; max residual: {fit['max_residual_mz']:.4f} m/z")
        print('Review OCR labels and peak candidates; blank m/z values are outside the labelled range.')
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(2, f'Calibration failed: {error}\n')


if __name__ == '__main__':
    main()
