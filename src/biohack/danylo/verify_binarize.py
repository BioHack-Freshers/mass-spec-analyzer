"""Verify binarisation on an invented black-and-white spectrum drawing."""
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from biohack.danylo.binarize import load_mask, process_image


def main() -> None:
    output = Path('cache/synthetic_verification')
    output.mkdir(parents=True, exist_ok=True, mode=0o700)
    original = Image.new('RGB', (640, 320), 'white')
    draw = ImageDraw.Draw(original)
    draw.line([(40, 20), (40, 280), (615, 280)], fill='black', width=2)
    for x, top in [(110, 180), (215, 70), (325, 135), (455, 40), (550, 205)]:
        draw.line([(x, 279), (x, top)], fill='black', width=2)
    original_path = output / 'synthetic_original.png'
    original.save(original_path)
    packed_path = output / 'synthetic_mask.npz'
    stats = process_image(original_path, packed_path, threshold=20)
    mask, threshold = load_mask(packed_path)
    rgb = np.asarray(original)
    expected = np.any(rgb != 255, axis=2).astype(np.uint8)
    errors = int(np.count_nonzero(mask != expected))
    assert isinstance(mask, np.ndarray) and mask.ndim == 2
    assert mask.shape == rgb.shape[:2] and mask.size == original.width * original.height
    assert set(np.unique(mask)).issubset({0, 1})
    assert threshold == 20 and errors == 0
    preview = Image.fromarray((1 - mask) * np.uint8(255))
    preview_path = output / 'synthetic_binary.png'
    preview.save(preview_path)
    comparison = Image.new('RGB', (original.width * 2, original.height), 'white')
    comparison.paste(original, (0, 0))
    comparison.paste(preview.convert('RGB'), (original.width, 0))
    comparison_path = output / 'comparison.png'
    comparison.save(comparison_path)
    print(f'Matrix shape (height, width): {mask.shape}; dtype: {mask.dtype}')
    print(f'Original pixels: {original.width * original.height}; matrix elements: {mask.size}')
    print(f'Unique matrix values: {np.unique(mask).tolist()}; conversion errors: {errors}')
    print(f'Foreground: {stats["foreground_percent"]:.3f}%')
    print(f'Matrix memory: {mask.nbytes:,} bytes; compressed cache: {packed_path.stat().st_size:,} bytes')
    print(f'Peak process RSS: {stats["peak_rss_bytes"] / 1024**2:.1f} MiB; time: {stats["seconds"]:.4f} s')
    print(f'Original (left) and binary preview (right): {comparison_path}')
    print(f'Packed matrix: {packed_path}')


if __name__ == '__main__':
    main()
