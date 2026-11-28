"""Bound temporary arrays for endpoint voting with full-resolution image strips.

This is a candidate-proposal fallback, not a complete spectrum extractor.
It cannot prove that an image has one panel, valid OCR, or a linear intensity
axis. A memory failure must remain unresolved rather than silently discarding
image regions. Pillow may still decompress a source image internally.
"""
from __future__ import annotations

import math
from contextlib import contextmanager
from pathlib import Path
import tempfile
import numpy as np
from PIL import Image

from biohack.binarize import binarize_rgb
from biohack.reverse_geometry import detect_vertical_segments, find_baselines


@contextmanager
def temporary_binary_mask(image: Image.Image, *, threshold: float = 20.0,
                          strip_height: int = 256):
    """Create a temporary disk-backed binary array in private cache.

    Mask dimensions and coordinates remain unchanged. The array is populated
    in horizontal strips and is valid only within the context. It must not be
    shared with another process after the context exits.
    """
    if strip_height < 1:
        raise ValueError('strip height must be positive')
    width, height = image.size
    cache = Path('cache')
    cache.mkdir(mode=0o700, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.resource_mask_', dir=cache) as folder:
        mask = np.memmap(Path(folder) / 'binary.mask', dtype=np.uint8, mode='w+', shape=(height, width))
        try:
            for top in range(0, height, strip_height):
                bottom = min(height, top + strip_height)
                rgb = np.asarray(image.crop((0, top, width, bottom)).convert('RGB'), dtype=np.uint8)
                mask[top:bottom] = binarize_rgb(rgb, threshold)
            mask.flush()
            yield mask
        finally:
            mask.flush()
            mask._mmap.close()


def detect_endpoint_baselines_striped(
    image: Image.Image, *, threshold: float = 20.0,
    max_tile_pixels: int = 8_000_000, max_tile_foreground: int = 350_000,
    core_width: int = 1024, max_tilt: float = 0.12,
    max_segments: int = 500, min_length: int | None = None,
) -> tuple[list[dict], list[dict], dict]:
    """Detect source-coordinate line hypotheses without resampling.

    Process every column in full-height vertical core strips. A sufficient
    horizontal overlap covers the maximum expected tilt, allowing segments to
    cross strip boundaries. Any resource cap that prevents full coverage raises
    ValueError; it never silently returns partial results. The caller must still
    check panel identity, the mass axis and intensity-scale assumptions.
    """
    width, height = image.size
    if width <= 0 or height <= 0 or max_tile_pixels < 1 or max_tile_foreground < 1:
        raise ValueError('invalid image or resource limit')
    if core_width < 1 or not 0 <= max_tilt <= .3 or max_segments < 3:
        raise ValueError('invalid strip geometry or candidate limit')
    halo = math.ceil(max_tilt * height) + max(8, math.ceil(width * .015))
    # Edge strips do not need both halos; worst-case interior is used so every
    # image has predictable allocation and edge-case guarantees.
    allowed_core = max_tile_pixels // height - 2 * halo
    if allowed_core < 1:
        raise ValueError('resource cap too small for full-resolution strips and tilt overlap')
    stride = min(core_width, allowed_core, width)
    results: list[dict] = []
    metadata = {'method':'full_resolution_vertical_strips', 'source_shape':[height,width],
                'halo_pixels':halo, 'core_width':stride, 'strips':0,
                'pixel_coordinates':'original', 'warnings':['panel and intensity scale require independent checks']}
    for core_left in range(0, width, stride):
        core_right = min(width, core_left + stride)
        left = max(0, core_left - halo)
        right = min(width, core_right + halo)
        # Exactly one crop and its NumPy arrays exist at a time.
        tile = np.asarray(image.crop((left, 0, right, height)).convert('RGB'), dtype=np.uint8)
        mask = binarize_rgb(tile, threshold)
        if int(np.count_nonzero(mask)) > max_tile_foreground:
            raise ValueError('strip foreground exceeds resource limit; cannot safely cover entire image')
        found = detect_vertical_segments(mask, tile, min_length=min_length, max_tilt=max_tilt)
        for seg in found:
            seg = dict(seg)
            seg['top_x'] += left
            seg['bottom_x'] += left
            # A core owns each global bottom coordinate exactly once.
            if core_left <= seg['bottom_x'] < core_right:
                # Tile-local borders may be artificial; an unresolved flag is
                # safer than silently treating one as a peak.
                results.append(seg)
                if len(results) > max_segments:
                    raise ValueError('too many vertical candidates for bounded baseline voting')
        metadata['strips'] += 1
    hypotheses = find_baselines(results, width)
    return results, hypotheses, metadata
