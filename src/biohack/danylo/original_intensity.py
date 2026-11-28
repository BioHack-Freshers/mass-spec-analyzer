"""Audit cached original candidate masses against recomputed peak geometry.

The original batch CSV contains candidate m/z values, not validated peaks or
intensities. This module never treats a matching coordinate as proof that a
candidate is a genuine peak, a linear intensity scale, or an untruncated peak.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from biohack.danylo.binarize import load_mask
from biohack.danylo.geometry import transform_points
from biohack.danylo.recovery_geometry import baseline_candidates, detect_baseline, normalise_reviewed_peaks


def match_original_masses(masses: list[float], geometry_candidates: list[dict],
                          calibration: dict, matrix: np.ndarray,
                          tolerance_mz: float = 0.000051) -> tuple[list[dict], list[dict]]:
    """Match cached rounded masses to candidate bases, rejecting ambiguity.

    Masses were emitted at four decimals; tolerance permits rounding only. The
    two geometry algorithms need not identify exactly the same peak centre, so
    failure to match must remain unresolved rather than assigning a nearest peak.
    """
    if tolerance_mz <= 0:
        raise ValueError('mass matching tolerance must be positive')
    matrix = np.asarray(matrix, dtype=float)
    if matrix.shape != (3, 3):
        raise ValueError('expected a 3x3 geometry matrix')
    slope = float(calibration['slope_mz_per_pixel'])
    intercept = float(calibration['intercept_mz'])
    if not np.isfinite(slope) or slope <= 0 or not np.isfinite(intercept):
        raise ValueError('invalid calibration')
    positions = np.asarray([[p['original_base_x'], p['original_base_y']] for p in geometry_candidates], dtype=float).reshape(-1, 2)
    predicted = transform_points(positions, matrix)[:, 0] * slope + intercept
    matched, issues, used = [], [], set()
    for mass in masses:
        mass = float(mass)
        hits = np.flatnonzero(np.abs(predicted - mass) <= tolerance_mz)
        if len(hits) != 1 or int(hits[0]) in used:
            issues.append({'mz': mass, 'reason': 'no unique geometry match'})
            continue
        index = int(hits[0]); used.add(index)
        matched.append({**geometry_candidates[index], 'mz': mass, 'matched_predicted_mz': float(predicted[index])})
    return matched, issues


def audit_original_image(image: Path, masses: list[float], *, cache_root: Path = Path('cache/binarized_images')) -> dict:
    """Recompute geometric height candidates with cached calibration, no OCR.

    Returns per-image audit; intensities are deliberately unavailable until
    scale, spectral candidate identity and nontruncation are independently
    validated. Raises on missing/stale cache or ambiguous baseline.
    """
    image = Path(image)
    folder = cache_root / image.name / 'threshold_20'
    geometry = json.loads((folder / 'geometry.json').read_text())
    digest = hashlib.sha256()
    with image.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    if not geometry.get('source_sha256') or digest.hexdigest() != geometry['source_sha256']:
        raise ValueError('geometry fingerprint missing or differs from source image')
    if geometry.get('status') != 'estimated':
        raise ValueError('cached geometry not estimated')
    details = json.loads((folder / 'calibration_details.json').read_text())
    mask, threshold = load_mask(folder / 'binary_mask.npz')
    if threshold != 20:
        raise ValueError('unexpected cached threshold')
    baseline = detect_baseline(mask)
    peaks = baseline_candidates(mask, baseline)
    matched, issues = match_original_masses(masses, peaks, details['calibration'], geometry['matrix'])
    return {'image': image.name, 'baseline': baseline, 'candidates': matched,
            'unmatched': issues, 'relative_intensity': None,
            'status': 'review_required',
            'reason': 'peak identities, linear intensity scale and untruncated maximum not independently verified'}


def calculate_reviewed_intensities(audit: dict, *, linear_scale_verified: bool,
                                   verified_candidates: bool, untruncated_max: bool) -> list[dict]:
    """Compute relative intensities only after explicit independent review."""
    if audit['unmatched']:
        raise ValueError('some original masses lack an unambiguous geometry match')
    return normalise_reviewed_peaks(audit['candidates'], linear_scale_verified=linear_scale_verified,
                                    verified_candidates=verified_candidates,
                                    untruncated_max=untruncated_max)


def main() -> None:
    import argparse
    import csv
    import os
    import re
    import tempfile
    import time
    from collections import defaultdict

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--batch-csv', type=Path, default=Path('cache/mz_results/candidate_peaks_20261128_141017_340419.csv'))
    parser.add_argument('--images', type=Path, default=Path('data/spectra_images'))
    parser.add_argument('--retry-failures', action='store_true', help='retry previously unresolved items')
    args = parser.parse_args()
    try:
        content = args.batch_csv.read_bytes()
        batch_key = hashlib.sha256(content).hexdigest()[:16]
        with args.batch_csv.open(newline='', encoding='utf-8') as stream:
            reader = csv.DictReader(stream)
            if not reader.fieldnames or not {'image', 'mz'}.issubset(reader.fieldnames):
                raise ValueError('batch CSV must include image and mz columns')
            groups = defaultdict(list)
            for row in reader:
                name = row['image']
                if not re.fullmatch(r'[0-9]+\.(?:png|jpg|jpeg)', name, re.IGNORECASE):
                    raise ValueError('unsafe or unsupported image name in CSV')
                mass = float(row['mz'])
                if not np.isfinite(mass) or mass <= 0:
                    raise ValueError('invalid mass in original CSV')
                groups[name].append(mass)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f'Unable to read original batch: {error}\n')
    output = Path('cache/original_intensity_audit') / batch_key
    output.mkdir(parents=True, exist_ok=True, mode=0o700)
    count = len(groups)
    done = cached = candidates = unresolved = 0
    start = time.perf_counter()
    for index, name in enumerate(sorted(groups), 1):
        path = output / (name + '.json')
        result = None
        if path.exists():
            try:
                prior = json.loads(path.read_text())
                if not args.retry_failures or prior.get('status') == 'review_required':
                    result = prior
                    cached += 1
            except (OSError, ValueError):
                pass
        if result is None:
            try:
                result = audit_original_image(args.images / name, groups[name])
            except (OSError, ValueError, KeyError, TypeError, IndexError) as error:
                result = {'image': name, 'status': 'unresolved', 'reason': str(error),
                          'relative_intensity': None}
            fd, temporary = tempfile.mkstemp(prefix='.audit_', suffix='.json', dir=output)
            try:
                with os.fdopen(fd, 'w', encoding='utf-8') as stream:
                    json.dump(result, stream, indent=2, allow_nan=False)
                    stream.flush()
                    os.fsync(stream.fileno())
                os.replace(temporary, path)
            finally:
                if os.path.exists(temporary):
                    os.unlink(temporary)
        done += 1
        if result.get('status') == 'review_required':
            candidates += 1
        else:
            unresolved += 1
        elapsed = time.perf_counter() - start
        remaining = elapsed / index * (count - index)
        print(f'[{index}/{count}] {name}: {result.get("status")} | '
              f'candidate geometry {candidates}, unresolved {unresolved}, cached {cached}; '
              f'elapsed {elapsed:.1f}s, estimated remaining {remaining:.1f}s', flush=True)
    print(f'Audit output: {output.resolve()}')
    print('No intensity is assigned without independent verification of scale, peak identities and truncation.')


if __name__ == '__main__':
    main()
