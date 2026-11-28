"""Estimate graph-axis geometry and transform coordinates without resampling images.

Model: two dominant, approximately horizontal/vertical straight axes. The
estimator is not a general perspective or nonlinear distortion correction.
Coordinates are (x, y), with y increasing downward.
"""
from __future__ import annotations

import argparse
import json
import hashlib
import os
from pathlib import Path

import numpy as np
from PIL import Image

from biohack.danylo.binarize import binarize_rgb


def _dominant_slope(mask: np.ndarray, horizontal: bool, max_angle: float, step: float) -> tuple[float, int]:
    """Hough-style accumulator for lines y=m*x+b or x=m*y+b."""
    y, x = np.nonzero(mask)
    if not x.size:
        raise ValueError('image has no foreground pixels')
    along, across = (x, y) if horizontal else (y, x)
    # Sample points uniformly for bounded accumulator work on dense images.
    if len(along) > 250_000:
        take = np.linspace(0, len(along) - 1, 250_000, dtype=np.int64)
        along, across = along[take], across[take]
    best = (-1, 0.0)
    for angle in np.arange(-max_angle, max_angle + step / 2, step):
        slope = np.tan(np.deg2rad(angle))
        bins = np.rint(across - slope * along).astype(np.int64)
        bins -= bins.min()
        count = int(np.bincount(bins).max())
        if count > best[0]:
            best = (count, slope)
    return best[1], best[0]


def estimate_correction(mask: np.ndarray, *, max_angle: float = 12.0,
                        angle_step: float = 0.1, tolerance_degrees: float = 0.4) -> dict:
    """Estimate source-to-corrected homogeneous affine matrix and diagnostics.

    A long line must receive support from at least 20% of its image dimension.
    Treat scores and the straight-axis assumption as limitations, not proof that
    a particular line is a graph axis. Raises ValueError on inadequate evidence.
    """
    if mask.ndim != 2 or not mask.size or not np.all((mask == 0) | (mask == 1)):
        raise ValueError('mask must be a nonempty 2D binary array')
    if not 0 < max_angle < 45 or not 0 < angle_step <= max_angle or tolerance_degrees < 0:
        raise ValueError('invalid angle search parameters')
    h, hs = _dominant_slope(mask, True, max_angle, angle_step)
    v, vs = _dominant_slope(mask, False, max_angle, angle_step)
    height, width = mask.shape
    if hs < max(10, int(width * .2)) or vs < max(10, int(height * .2)):
        raise ValueError('insufficient evidence for long horizontal and vertical axes')
    h_angle = float(np.rad2deg(np.arctan(h)))
    v_angle = float(np.rad2deg(np.arctan(v)))  # deviation from downwards vertical
    # v=-h for perpendicular axes. Preserve identity for already aligned data.
    aligned = max(abs(h_angle), abs(v_angle)) <= tolerance_degrees
    if aligned:
        matrix = np.eye(3)
        mode = 'identity'
    elif abs(h_angle + v_angle) <= tolerance_degrees:
        # True rotation, preserving Euclidean distances.
        angle = np.deg2rad(h_angle)
        c, s = np.cos(angle), np.sin(angle)
        matrix = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1.]])
        mode = 'rotation'
    else:
        # Unit source axis vectors, so the affine map aligns both axes while
        # preserving distances along each axis; off-axis distances may change.
        horizontal = np.array([1., h]); horizontal /= np.linalg.norm(horizontal)
        vertical = np.array([v, 1.]); vertical /= np.linalg.norm(vertical)
        basis = np.column_stack((horizontal, vertical))
        matrix = np.eye(3)
        matrix[:2, :2] = np.linalg.inv(basis)
        mode = 'affine'
    return {'matrix': matrix, 'inverse_matrix': np.linalg.inv(matrix), 'mode': mode,
            'horizontal_angle_degrees': h_angle, 'vertical_deviation_degrees': v_angle,
            'horizontal_support': hs, 'vertical_support': vs,
            'source_shape': (height, width)}


def transform_points(points: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Map (..., 2) source (x,y) points; use inverse_matrix to map back."""
    points = np.asarray(points, dtype=float)
    matrix = np.asarray(matrix, dtype=float)
    if points.ndim < 1 or points.shape[-1] != 2 or matrix.shape != (3, 3):
        raise ValueError('expected points (..., 2) and a 3x3 matrix')
    return points @ matrix[:2, :2].T + matrix[:2, 2]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('image', type=Path)
    parser.add_argument('--threshold', type=float, default=20)
    args = parser.parse_args()
    with Image.open(args.image) as image:
        mask = binarize_rgb(np.asarray(image.convert('RGB')), args.threshold)
    try:
        result = estimate_correction(mask)
    except ValueError as error:
        parser.exit(2, f'Geometry not estimated: {error}\n')
    serializable = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in result.items()}
    serializable['source_image'] = str(args.image.resolve())
    digest = hashlib.sha256()
    with args.image.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    serializable['source_sha256'] = digest.hexdigest()
    serializable['threshold'] = args.threshold
    key = hashlib.sha256(f'{args.image.resolve()}\0{float(args.threshold).hex()}'.encode()).hexdigest()[:12]
    folder = Path('cache/geometry') / f'{args.image.name}-{key}'
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    destination = folder / 'transform.json'
    fd = os.open(destination, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w', encoding='utf-8') as stream:
        json.dump(serializable, stream, indent=2)
    print(json.dumps(serializable, indent=2))
    print(f'Private transformation file: {destination}')


if __name__ == '__main__':
    main()
