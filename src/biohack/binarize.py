"""Convert spectrum images to packed, locally cached foreground masks."""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import resource
import sys
import time

import numpy as np
from PIL import Image


def binarize_rgb(rgb: np.ndarray, threshold: float = 20) -> np.ndarray:
    """Return H x W uint8 mask; pixels at distance <= threshold are background."""
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError("threshold must be a finite non-negative number")
    if rgb.dtype != np.uint8 or rgb.ndim != 3 or rgb.shape[2] != 3:
        raise ValueError("expected a uint8 RGB array of shape (height, width, 3)")
    height, width = rgb.shape[:2]
    mask = np.empty((height, width), dtype=np.uint8)
    # Restrict temporary signed arrays to a small strip even for large images.
    for start in range(0, height, 128):
        strip = rgb[start:start + 128].astype(np.int32)
        strip -= 255
        squared = np.sum(strip * strip, axis=2, dtype=np.int32)
        mask[start:start + 128] = squared > threshold * threshold
    return mask


def load_mask(path: Path) -> tuple[np.ndarray, float]:
    """Read a cache file, returning the binary matrix and threshold."""
    with np.load(path, allow_pickle=False) as archive:
        height, width = map(int, archive['shape'])
        threshold = float(archive['threshold'])
        mask = np.unpackbits(archive['packed'], count=height * width).reshape(height, width)
    return mask, threshold


def process_image(path: Path, destination: Path, threshold: float = 20) -> dict:
    """Process one image and write packed bits with its shape and threshold."""
    start = time.perf_counter()
    with Image.open(path) as image:
        # RGB conversion is explicit, including for grayscale and RGBA inputs.
        rgb = np.asarray(image.convert('RGB'), dtype=np.uint8)
    mask = binarize_rgb(rgb, threshold)
    foreground = 100.0 * np.count_nonzero(mask) / mask.size
    destination.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    # Restrict cache contents even when the caller's umask is permissive.
    fd = os.open(destination, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'wb') as stream:
        np.savez_compressed(stream, packed=np.packbits(mask),
                            shape=np.asarray(mask.shape, dtype=np.int64),
                            threshold=np.float64(threshold))
    # ru_maxrss is a process lifetime high-water mark, not per-image allocation.
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_bytes = peak if sys.platform == 'darwin' else peak * 1024
    return {'seconds': time.perf_counter() - start, 'peak_rss_bytes': peak_bytes,
            'foreground_percent': foreground, 'shape': mask.shape}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='image file or directory')
    parser.add_argument('--threshold', type=float, default=20.0)
    parser.add_argument('--cache-dir', type=Path, default=Path('cache/binary_masks'))
    args = parser.parse_args()
    if not np.isfinite(args.threshold) or args.threshold < 0:
        parser.error('threshold must be a finite non-negative number')
    if not args.input.exists():
        parser.error('input does not exist')
    paths = ([args.input] if args.input.is_file() else
             (p for p in sorted(args.input.rglob('*')) if p.is_file()))
    count = 0
    for path in paths:
        if path.suffix.lower() not in {'.png', '.jpg', '.jpeg'}:
            continue
        # A digest of the resolved path prevents same-name collisions; threshold
        # is part of the key so runs at different thresholds remain distinct.
        key = hashlib.sha256(f'{path.resolve()}\0{args.threshold.hex()}'.encode()).hexdigest()
        output = args.cache_dir / (key + '.npz')
        result = process_image(path, output, args.threshold)
        print(f"{path}: {result['shape'][1]}x{result['shape'][0]}, "
              f"{result['seconds']:.3f}s, peak process RSS "
              f"{result['peak_rss_bytes'] / 1024**2:.1f} MiB, "
              f"foreground {result['foreground_percent']:.2f}%, cache {output}")
        count += 1
    if not count:
        parser.error('no PNG or JPEG images found')


if __name__ == '__main__':
    main()
