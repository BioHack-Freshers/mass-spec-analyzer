"""Find candidate vertical sticks in a binary spectrum, in pixel coordinates.

Supply an axis-aligned plot rectangle and baseline. This simple method is for
stick spectra and does not calibrate m/z or intensity, remove axes, handle
rotated plots, or distinguish text and grid lines from peaks reliably.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path

import numpy as np

from biohack.danylo.binarize import load_mask


def find_peaks(mask: np.ndarray, left: int, top: int, right: int, baseline: int,
               min_height: int = 8, max_gap: int = 1) -> list[dict]:
    """Find connected vertical foreground runs; coordinates are original pixels.

    Rectangle uses inclusive left/top/right and baseline coordinates. Runs must
    reach within max_gap+1 pixels of the baseline, which is excluded so the
    horizontal axis cannot join neighbouring columns. Adjacent matching columns
    are grouped into a single candidate.
    """
    if mask.ndim != 2 or not np.all((mask == 0) | (mask == 1)):
        raise ValueError('mask must be a 2D binary matrix')
    h, w = mask.shape
    if not (0 <= left <= right < w and 0 <= top < baseline < h):
        raise ValueError('plot bounds must lie inside the image, with top above baseline')
    if min_height < 1 or max_gap < 0:
        raise ValueError('minimum height must be positive and gap non-negative')
    candidates = []
    # Exclude the outer plot columns to avoid vertical border axes.
    for x in range(left + 1, right):
        gap = 0
        tip = None
        for y in range(baseline - 1, top - 1, -1):
            if mask[y, x]:
                tip = y
                gap = 0
            else:
                gap += 1
                if gap > max_gap:
                    break
        if tip is not None and baseline - tip >= min_height:
            candidates.append((x, tip))
    groups = []
    for x, tip in candidates:
        if not groups or x != groups[-1][-1][0] + 1:
            groups.append([])
        groups[-1].append((x, tip))
    peaks = []
    for group in groups:
        # Use median column and highest point; report bounds so thick peaks and
        # touching objects remain visible to the user.
        x = (group[0][0] + group[-1][0]) // 2
        tip = min(y for _, y in group)
        peaks.append({'x_pixel': x, 'tip_y_pixel': tip, 'baseline_y_pixel': baseline,
                      'height_pixels': baseline - tip,
                      'left_x_pixel': group[0][0], 'right_x_pixel': group[-1][0]})
    return peaks


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix', type=Path, help='binary_mask.npz from the binarisation step')
    parser.add_argument('--plot', nargs=4, type=int, required=True,
                        metavar=('LEFT', 'TOP', 'RIGHT', 'BASELINE'),
                        help='plot bounds in original pixel coordinates (inclusive)')
    parser.add_argument('--min-height', type=int, default=8)
    parser.add_argument('--max-gap', type=int, default=1)
    args = parser.parse_args()
    try:
        mask, threshold = load_mask(args.matrix)
        peaks = find_peaks(mask, *args.plot, min_height=args.min_height, max_gap=args.max_gap)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f'Error: {error}\n')
    key = hashlib.sha256(f'{args.matrix.resolve()}\0{args.plot}\0{args.min_height}\0{args.max_gap}'.encode()).hexdigest()[:12]
    folder = Path('cache/peak_candidates') / key
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    output = folder / 'peaks_pixels.csv'
    columns = ['x_pixel', 'tip_y_pixel', 'baseline_y_pixel', 'height_pixels', 'left_x_pixel', 'right_x_pixel']
    fd = os.open(output, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(peaks)
    print(f'Matrix: {args.matrix} ({mask.shape[1]} x {mask.shape[0]}, threshold {threshold:g})')
    print(f'Candidates: {len(peaks)}; saved to {output.resolve()}')
    for p in peaks:
        print(f"x={p['x_pixel']}, top y={p['tip_y_pixel']}, height={p['height_pixels']} px")
    print('Candidates need review. Pixel positions and heights are not calibrated spectrum values.')


if __name__ == '__main__':
    main()
