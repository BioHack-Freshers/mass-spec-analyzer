"""Experimental local workflow: image to candidate m/z CSV.

This workflow is intended for single-panel, near-upright stick spectra with
visible linear axis labels. It is not validated for every kind of spectrum.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import sys
import subprocess
import tempfile

import numpy as np

from biohack.danylo.binarize import load_mask
from biohack.danylo.calibrate_mz import calibrate_image
from biohack.danylo.geometry import transform_points
from biohack.danylo.inspect_image import inspect_image
from biohack.danylo.peaks import find_peaks


def select_images(path: Path, name: str | None, all_images: bool, list_only: bool) -> list[Path]:
    if path.is_file():
        if name or all_images or list_only:
            raise ValueError('selection options require an image folder')
        if path.suffix.lower() not in {'.png', '.jpg', '.jpeg'}:
            raise ValueError('image must be PNG or JPEG')
        return [path]
    if not path.is_dir():
        raise ValueError('image folder does not exist')
    images = sorted(p for p in path.iterdir() if p.is_file() and p.suffix.lower() in {'.png', '.jpg', '.jpeg'})
    if not images:
        raise ValueError('no PNG or JPEG images found in the folder')
    if list_only or all_images:
        return images
    if not name:
        raise ValueError('choose --name IMAGE, --all, or --list')
    matches = [p for p in images if p.name == name]
    matches = matches or [p for p in images if p.stem == name]
    if len(matches) != 1:
        raise ValueError('image name not found or ambiguous; include the extension')
    return matches


def detect_candidates(mask: np.ndarray, geometry: dict) -> list[dict]:
    """Estimate axis positions and collect vertical-stick candidates.

    Transform foreground coordinates to a corrected raster using nearest pixels.
    Candidate heights are approximate; validate on the original image.
    """
    if geometry.get('status') != 'estimated':
        raise ValueError('geometry could not be estimated')
    matrix = np.asarray(geometry['matrix'], dtype=float)
    inverse = np.asarray(geometry['inverse_matrix'], dtype=float)
    y, x = np.nonzero(mask)
    if not len(x):
        raise ValueError('empty binary image')
    points = np.rint(transform_points(np.column_stack((x, y)), matrix)).astype(int)
    shift = points.min(axis=0)
    points -= shift
    height, width = int(points[:, 1].max()) + 1, int(points[:, 0].max()) + 1
    if height * width > mask.size * 4:
        raise ValueError('estimated geometry expands image excessively')
    corrected = np.zeros((height, width), dtype=np.uint8)
    corrected[points[:, 1], points[:, 0]] = 1
    del points, x, y
    rows = corrected.sum(axis=1)
    axis_row = int(np.argmax(rows))
    if rows[axis_row] < .2 * width:
        raise ValueError('horizontal axis could not be detected')
    # Find contiguous rows in the detected axis band, not other graph lines.
    baseline = axis_row
    while baseline > 0 and rows[baseline - 1] >= rows[axis_row] * .9:
        baseline -= 1
    axis_pixels = np.flatnonzero(corrected[axis_row])
    left_edge, right = int(axis_pixels[0]), int(axis_pixels[-1])
    cols = corrected[:baseline, :].sum(axis=0)
    if cols.max() < .2 * height:
        raise ValueError('vertical axis could not be detected')
    axis_x = int(np.argmax(cols))
    left = axis_x
    while left + 1 < width and cols[left + 1] >= cols[axis_x] * .9:
        left += 1
    if left < left_edge or left >= right - 2:
        raise ValueError('estimated axes are not consistent')
    axis_ys = np.flatnonzero(corrected[:baseline, axis_x])
    if not len(axis_ys):
        raise ValueError('vertical axis has no visible extent')
    top = int(axis_ys.min())
    if baseline <= top:
        raise ValueError('invalid plot bounds')
    candidates = find_peaks(corrected, left, top, right, baseline, min_height=12, max_gap=3)
    if not candidates:
        raise ValueError('no candidate peaks detected; image may require another method')
    result = []
    for peak in candidates:
        corrected_base = np.array([peak['x_pixel'] + shift[0], baseline + shift[1]], dtype=float)
        original_base = transform_points(corrected_base, inverse)
        result.append({'corrected_x': float(corrected_base[0]),
                       'original_base_y': float(original_base[1])})
    return result


def process_one(image: Path, threshold: float) -> tuple[list[float], int]:
    result = inspect_image(image, threshold)
    mask, _ = load_mask(result['packed'])
    candidates = detect_candidates(mask, result['geometry'])
    calibration = calibrate_image(image, result['geometry'], candidates)
    # Retain evidence privately so each calibration can be audited.
    diagnostics = result['geometry_file'].parent / 'calibration_details.json'
    fd = os.open(diagnostics, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w', encoding='utf-8') as stream:
        json.dump({'calibration': calibration, 'candidate_coordinates': candidates}, stream, indent=2)
    values = [calibration['slope_mz_per_pixel'] * c['corrected_x'] + calibration['intercept_mz']
              for c in candidates if calibration['x_min'] <= c['corrected_x'] <= calibration['x_max']]
    if not values:
        raise ValueError('no candidate peaks lie within the calibrated label range')
    return values, len(candidates) - len(values)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, nargs='?', default=Path('data/spectra_images'), help='image or folder')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--name', help='image filename or unique spectrum ID in folder')
    group.add_argument('--all', action='store_true', help='process all images in folder')
    group.add_argument('--list', action='store_true', help='list images without processing')
    parser.add_argument('--threshold', type=float, default=20.0)
    args = parser.parse_args()
    try:
        images = select_images(args.input, args.name, args.all, args.list)
    except ValueError as error:
        parser.error(str(error))
    if args.list:
        for image in images: print(image.name)
        return
    if not np.isfinite(args.threshold) or args.threshold < 0:
        parser.error('threshold must be a finite non-negative number')
    if shutil.which('tesseract') is None:
        parser.error('tesseract is not on PATH; activate the biohack environment')
    # Atomic replacement: an interrupted run does not produce a partial CSV.
    output_dir = Path('cache/mz_results')
    output_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S_%f')
    destination = output_dir / f'candidate_peaks_{stamp}.csv'
    successes = failures = total = 0
    fd, temporary = tempfile.mkstemp(prefix='.candidate_peaks_', suffix='.csv', dir=output_dir, text=True)
    try:
        with os.fdopen(fd, 'w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream)
            writer.writerow(['image', 'mz'])
            for index, image in enumerate(images, 1):
                print(f'[{index}/{len(images)}] {image.name}', flush=True)
                try:
                    values, excluded = process_one(image, args.threshold)
                except (OSError, ValueError, KeyError, RuntimeError, subprocess.CalledProcessError) as error:
                    failures += 1
                    print(f'  FAILED: {error}', file=sys.stderr, flush=True)
                    continue
                for value in values: writer.writerow([image.name, f'{value:.4f}'])
                successes += 1
                total += len(values)
                print(f'  {len(values)} candidates; {excluded} outside labelled range omitted', flush=True)
        if successes:
            os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary): os.unlink(temporary)
    if successes:
        print(f'Candidate spreadsheet: {destination.resolve()}')
    else:
        print('No candidate spreadsheet was created.')
    print(f'Images succeeded: {successes}; failed: {failures}; candidate rows: {total}')
    print('Results are experimental: inspect axes, OCR labels, and candidate peaks before use.')
    if failures: raise SystemExit(1)


if __name__ == '__main__':
    main()
