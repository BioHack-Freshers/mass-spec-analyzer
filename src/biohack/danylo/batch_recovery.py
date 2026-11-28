"""Resume local recovery attempts without changing existing spectrum results.

One JSON record is saved atomically after every image. Candidates and m/z are
preliminary; this stage does not claim to verify a linear intensity scale,
classify each peak, or rule out truncation. Relative intensity therefore remains
missing until those assumptions have been verified. No network calls are made.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time

import numpy as np
from PIL import Image

from biohack.danylo.binarize import binarize_rgb, load_mask
from biohack.danylo.ocr_recovery import recover_calibration
from biohack.danylo.recovery_geometry import baseline_candidates, detect_baseline


VERSION = 1
IMAGE_SUFFIXES = {'.png', '.jpg', '.jpeg'}


def read_manifest(manifest: Path) -> list[str]:
    with manifest.open(newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or 'image' not in reader.fieldnames:
            raise ValueError('manifest requires an image column')
        names = [row['image'].strip() for row in reader]
    if not names or len(names) != len(set(names)):
        raise ValueError('manifest must contain distinct image filenames')
    if any(not name or Path(name).name != name or Path(name).suffix.lower() not in IMAGE_SUFFIXES
           for name in names):
        raise ValueError('manifest contains an invalid image filename')
    return names


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def cached_mask(image: Path, image_sha: str, threshold: float) -> np.ndarray | None:
    """Only reuse a cached mask when its source fingerprint and dimensions match."""
    folder = Path('cache/binarized_images') / image.name / f'threshold_{threshold:g}'
    try:
        geometry = json.loads((folder / 'geometry.json').read_text())
        if geometry.get('source_sha256') != image_sha or float(geometry.get('threshold')) != threshold:
            return None
        mask, mask_threshold = load_mask(folder / 'binary_mask.npz')
        if threshold != mask_threshold:
            return None
        return mask
    except (OSError, ValueError, TypeError, KeyError):
        return None


def _axis_parameters(baseline: dict, shape: tuple[int, int]) -> tuple:
    """Map corrected baseline to original x/y, with a broad label crop."""
    h, w = shape
    c, s, base = baseline['cos'], baseline['sin'], baseline['baseline_y']
    if abs(c) < .9:
        raise ValueError('baseline angle exceeds OCR assumptions')
    x1, y1 = c * baseline['left'] - s * base, s * baseline['left'] + c * base
    x2, y2 = c * baseline['right'] - s * base, s * baseline['right'] + c * base
    left, right = max(0, math.ceil(min(x1,x2))), min(w - 1, math.floor(max(x1,x2)))
    if right <= left + 2:
        raise ValueError('baseline projects outside the original image')
    # y = (base + s*x)/c in original coordinates.
    base_y = (base + s * left) / c
    end_y = (base + s * right) / c
    top = max(0, int(math.floor(min(base_y, end_y) - max(8, h * .025))))
    bottom = min(h, int(math.ceil(max(base_y, end_y) + max(35, h * .16))))
    if bottom <= top:
        raise ValueError('axis label crop does not fit in the image')
    matrix = np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]])
    return (0, top, w, bottom), base_y, left, right, s / c, matrix


def recover_one(image: Path, threshold: float = 20.) -> dict:
    start = time.perf_counter()
    record = {'schema_version': VERSION, 'image': image.name, 'status': 'failed',
              'failure_stage': None, 'reason': None, 'attempts': [],
              'preliminary_candidates': [], 'accepted_peaks': [],
              'intensity_status': 'not measured: scale, peak identities and untruncated maximum need review',
              'measurement_confidence': 'unverified'}
    stage = 'source'
    try:
        digest = sha256(image)
        record['source_sha256'] = digest
        record['threshold'] = threshold
        with Image.open(image) as original:
            rgb = original.convert('RGB')
        stage = 'binarisation'
        mask = cached_mask(image, digest, threshold)
        if mask is not None and mask.shape == (rgb.height, rgb.width):
            record['mask_source'] = 'verified_cache'
        else:
            mask = binarize_rgb(np.asarray(rgb), threshold)
            record['mask_source'] = 'original_image'
        stage = 'baseline'
        # Distinct binarisation thresholds recover faint or interrupted lines;
        # each attempt is recorded and the input image remains unchanged.
        baseline = None
        for current in dict.fromkeys((threshold, 10., 30.)):
            attempt_mask = mask if current == threshold else binarize_rgb(np.asarray(rgb), current)
            try:
                baseline = detect_baseline(attempt_mask)
                mask = attempt_mask
                record['attempts'].append({'stage':'baseline', 'threshold':current, 'outcome':'estimated'})
                record['baseline_threshold'] = current
                break
            except ValueError as error:
                record['attempts'].append({'stage':'baseline', 'threshold':current, 'outcome':'failed', 'reason':str(error)})
        if baseline is None:
            raise ValueError('all baseline attempts failed: ' + '; '.join(a['reason'] for a in record['attempts']))
        record['baseline'] = baseline
        stage = 'candidates'
        peaks = baseline_candidates(mask, baseline)
        if not peaks:
            raise ValueError('no baseline-connected candidate peaks detected')
        record['candidate_count'] = len(peaks)
        # Preserve preliminary coordinates and heights even if calibration fails.
        record['preliminary_candidates'] = peaks
        stage = 'calibration'
        box, y, left, right, slope, matrix = _axis_parameters(baseline, mask.shape)
        fit = recover_calibration(rgb, mask, box, y, left, right, matrix, baseline_slope=slope)
        record['calibration'] = fit
        for peak in peaks:
            x = peak['corrected_x']
            if fit['x_min'] <= x <= fit['x_max']:
                peak['preliminary_mz'] = fit['slope_mz_per_pixel'] * x + fit['intercept_mz']
                peak['calibration_region'] = 'interpolated'
            else:
                peak['preliminary_mz'] = None
                peak['calibration_region'] = 'outside_labelled_range'
            peak['relative_intensity'] = None
            peak['measurement_status'] = 'candidate_needs_review'
        if not any(p['preliminary_mz'] is not None for p in peaks):
            raise ValueError('no candidate peaks within the calibrated label range')
        record['status'] = 'needs_review'
        record['reason'] = 'candidate identity and intensity scale require validation'
    except Exception as error:
        record['failure_stage'] = stage
        record['reason'] = f'{type(error).__name__}: {error}'
    record['elapsed_seconds'] = time.perf_counter() - start
    return record


def _save_atomic(destination: Path, value: dict) -> None:
    fd, name = tempfile.mkstemp(dir=destination.parent, prefix='.tmp-', suffix='.json')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as out:
            json.dump(value, out, indent=2, allow_nan=False)
            out.flush()
            os.fsync(out.fileno())
        os.replace(name, destination)
    finally:
        if os.path.exists(name):
            os.unlink(name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, default=Path('cache/failure_analysis/failure_manifest.csv'))
    parser.add_argument('--images', type=Path, default=Path('data/spectra_images'))
    parser.add_argument('--out', type=Path, default=Path('cache/recovery_batch'))
    parser.add_argument('--threshold', type=float, default=20.)
    parser.add_argument('--retry-failed', action='store_true', help='retry previous failed attempts')
    args = parser.parse_args()
    if not np.isfinite(args.threshold) or args.threshold < 0:
        parser.error('threshold must be finite and non-negative')
    try:
        names = read_manifest(args.manifest)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    folder = args.out / 'images'
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    start = time.perf_counter()
    statuses = {'failed': 0, 'needs_review': 0}
    resumed = 0
    for i, name in enumerate(names, 1):
        source = args.images / name
        path = folder / (name + '.json')
        record = None
        if path.exists():
            try:
                previous = json.loads(path.read_text())
                if (previous.get('schema_version') == VERSION and previous.get('image') == name and
                    previous.get('threshold') == args.threshold and
                    previous.get('source_sha256') == sha256(source) and
                    (previous.get('status') != 'failed' or not args.retry_failed)):
                    record = previous
                    resumed += 1
            except (OSError, ValueError, TypeError):
                pass
        if record is None:
            record = recover_one(source, args.threshold)
            _save_atomic(path, record)
        status = record.get('status', 'failed')
        statuses[status] = statuses.get(status, 0) + 1
        elapsed = time.perf_counter() - start
        eta = elapsed / i * (len(names) - i)
        print(f'[{i}/{len(names)}] {name}: {status}; review={statuses["needs_review"]}, '
              f'failed={statuses["failed"]}, reused={resumed}, elapsed={elapsed:.1f}s, ETA={eta:.1f}s'
              + (f'; {record["reason"]}' if record.get('reason') else ''), flush=True)
    print(f'Attempts complete. Records: {folder.resolve()}')
    if statuses['failed']:
        print('Some images failed. Their exact stage, error, and attempts are in the per-image JSON records.', file=sys.stderr)


if __name__ == '__main__':
    main()
