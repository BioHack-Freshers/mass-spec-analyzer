"""Low-level raster helpers: load an image and turn it into an ink map.

Everything downstream works on a float "darkness" array (0 = white page,
255 = solid ink) plus the original RGB, which we keep because some figures
colour their peak stems (green, blue) differently from their annotation
leader lines (grey).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image

INK_THRESHOLD = 100  # darkness above this counts as ink


@dataclass
class Raster:
    path: Path
    rgb: np.ndarray  # (H, W, 3) uint8
    dark: np.ndarray  # (H, W) int16, 0..255

    @property
    def height(self) -> int:
        return self.dark.shape[0]

    @property
    def width(self) -> int:
        return self.dark.shape[1]

    def mask(self, threshold: int = INK_THRESHOLD) -> np.ndarray:
        return self.dark > threshold


def load(path: str | Path) -> Raster:
    path = Path(path)
    im = Image.open(path).convert("RGB")
    rgb = np.asarray(im)
    dark = (255 - rgb.min(axis=2).astype(np.int16)).astype(np.int16)
    return Raster(path=path, rgb=rgb, dark=dark)


def _block_max(dark: np.ndarray, target: int) -> np.ndarray:
    """Downscale a darkness map, keeping the darkest pixel of each block."""
    f = int(max(dark.shape) // target)
    if f < 2:
        return dark
    h, w = (dark.shape[0] // f) * f, (dark.shape[1] // f) * f
    if h == 0 or w == 0:
        return dark
    return dark[:h, :w].reshape(h // f, f, w // f, f).max(axis=(1, 3))


def deskew(r: Raster, max_angle: float = 6.0) -> Raster:
    """A few of the figures arrive slightly rotated, which hides the axis
    rules from a row-wise search. Find the angle that makes the longest
    horizontal line of ink and straighten the page.

    The search runs on a thumbnail; only the winning angle is applied to the
    full-resolution image.
    """
    if _has_horizontal_rule(r.dark):
        return r

    # Shrink by keeping the darkest pixel of each block, not the average.
    # An axis rule is one pixel tall on a white page, so averaging dilutes it
    # below the ink threshold and the thumbnail loses the very line we are
    # trying to straighten. Taking the darkest pixel keeps it.
    small = Image.fromarray(_block_max(r.dark, 600).astype(np.uint8))

    def score(angle: float) -> float:
        # Nearest-neighbour for the same reason: interpolation would fade a
        # thin line back out again.
        rot = small.rotate(angle, resample=Image.NEAREST, fillcolor=0)
        b = np.asarray(rot) > INK_THRESHOLD
        return max(longest_run(row) for row in b) / b.shape[1]

    best_angle, best = 0.0, score(0.0)
    for angle in np.arange(-max_angle, max_angle + 1e-9, 0.5):
        s = score(float(angle))
        if s > best:
            best_angle, best = float(angle), s

    # Refine around the winner even when the coarse sweep stayed at zero.
    # A tilt of a third of a degree is invisible to the eye and leaves the
    # coarse sweep unmoved, but it walks a one-pixel axis rule down nine rows
    # across a wide figure, which is enough to hide it from a row-wise search
    # entirely. Those figures used to come out with no peaks at all.
    for step, span in ((0.1, 0.4), (0.02, 0.08)):
        lo, hi = best_angle - span, best_angle + span + 1e-9
        for angle in np.arange(lo, hi, step):
            s = score(float(angle))
            if s > best:
                best_angle, best = float(angle), s

    if best < 0.45 or abs(best_angle) < 1e-6:
        return r

    im = Image.fromarray(r.rgb).rotate(
        best_angle, resample=Image.BICUBIC, fillcolor=(255, 255, 255)
    )
    rgb = np.asarray(im)
    dark = (255 - rgb.min(axis=2).astype(np.int16)).astype(np.int16)
    return Raster(path=r.path, rgb=rgb, dark=dark)


def _has_horizontal_rule(dark: np.ndarray, frac: float = 0.5) -> bool:
    b = dark > INK_THRESHOLD
    need = frac * b.shape[1]
    return any(longest_run(row) >= need for row in b)


def longest_run(mask_1d: np.ndarray) -> int:
    """Length of the longest contiguous True run in a 1-D boolean array."""
    if not mask_1d.any():
        return 0
    # positions where the value changes
    padded = np.concatenate(([False], mask_1d, [False]))
    idx = np.flatnonzero(padded[1:] != padded[:-1])
    return int((idx[1::2] - idx[0::2]).max())


def run_spans(mask_1d: np.ndarray) -> list[tuple[int, int]]:
    """All contiguous True spans as (start, stop_exclusive)."""
    padded = np.concatenate(([False], mask_1d, [False]))
    idx = np.flatnonzero(padded[1:] != padded[:-1])
    return [(int(a), int(b)) for a, b in zip(idx[0::2], idx[1::2])]


def group_consecutive(values: list[int], gap: int = 2) -> list[list[int]]:
    """Group sorted integers that are within `gap` of each other."""
    out: list[list[int]] = []
    for v in sorted(values):
        if out and v - out[-1][-1] <= gap:
            out[-1].append(v)
        else:
            out.append([v])
    return out
