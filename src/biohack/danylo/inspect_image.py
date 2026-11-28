"""Create packed binary masks and PNG previews for images."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
from PIL import Image

from biohack.danylo.binarize import load_mask, process_image
from biohack.danylo.geometry import estimate_correction


def inspect_image(image: Path, threshold: float = 20.0) -> dict:
    """Save two private outputs for one PNG or JPEG and return their paths."""
    if not image.is_file() or image.suffix.lower() not in {'.png', '.jpg', '.jpeg'}:
        raise ValueError('provide an existing PNG or JPEG image')
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError('threshold must be a finite non-negative number')
    # The original filename includes the extension, so PNG/JPEG names differ.
    output = Path('cache/binarized_images') / image.name / f'threshold_{float(threshold):g}'
    output.mkdir(parents=True, exist_ok=True, mode=0o700)
    source_file = output / 'source_path.txt'
    source = str(image.resolve())
    if source_file.exists() and source_file.read_text(encoding='utf-8') != source:
        raise ValueError('another image with this filename already uses this output folder; rename the input image')
    fd = os.open(source_file, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w', encoding='utf-8') as stream:
        stream.write(source)
    packed = output / 'binary_mask.npz'
    preview = output / 'binary_preview.png'
    stats = process_image(image, packed, threshold)
    mask, _ = load_mask(packed)
    fd = os.open(preview, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'wb') as stream:
        Image.fromarray((1 - mask) * np.uint8(255)).save(stream, format='PNG')
    # The matrix and reconstructed preview stay in original pixel coordinates.
    # Save a separate coordinate transform rather than resampling the image.
    geometry_file = output / 'geometry.json'
    try:
        geometry = estimate_correction(mask)
        geometry = {key: value.tolist() if isinstance(value, np.ndarray) else value
                    for key, value in geometry.items()}
        geometry['status'] = 'estimated'
    except ValueError as error:
        geometry = {'status': 'not_estimated', 'reason': str(error)}
    geometry['source_image'] = source
    digest = hashlib.sha256()
    with image.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    geometry['source_sha256'] = digest.hexdigest()
    geometry['threshold'] = float(threshold)
    fd = os.open(geometry_file, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w', encoding='utf-8') as stream:
        json.dump(geometry, stream, indent=2)
    return {'packed': packed, 'preview': preview, 'geometry_file': geometry_file,
            'geometry': geometry, **stats}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='one image or a folder of images')
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument('--list', action='store_true', help='list image names without processing')
    selection.add_argument('--name', help='process an exact filename or unique filename without extension')
    parser.add_argument('--threshold', type=float, default=20.0)
    args = parser.parse_args()
    if not np.isfinite(args.threshold) or args.threshold < 0:
        parser.error('threshold must be a finite non-negative number')
    if args.input.is_file():
        if args.list or args.name:
            parser.error('--list and --name require a folder')
        images = [args.input]
    elif args.input.is_dir():
        # Only inspect the selected folder, avoiding accidental processing of outputs.
        images = sorted(p for p in args.input.iterdir()
                        if p.is_file() and p.suffix.lower() in {'.png', '.jpg', '.jpeg'})
    else:
        parser.error('input path does not exist')
    if not images:
        parser.error('no PNG or JPEG images found in the selected folder')
    if args.list:
        for image in images:
            print(image.name)
        print(f'Total: {len(images)} images')
        return
    if args.name:
        exact = [p for p in images if p.name == args.name]
        matches = exact or [p for p in images if p.stem == args.name]
        if len(matches) != 1:
            parser.error('image name not found or ambiguous; use the exact filename including extension')
        images = matches
    succeeded = failed = 0
    for image in images:
        try:
            result = inspect_image(image, args.threshold)
        except (ValueError, OSError) as error:
            print(f"Error processing {image}: {error}")
            failed += 1
            continue
        succeeded += 1
        print(f"Image: {image} ({result['shape'][1]} x {result['shape'][0]})")
        print(f"Threshold: {args.threshold:g}; foreground: {result['foreground_percent']:.2f}%")
        print(f"Binarisation time: {result['seconds']:.3f} s; peak process memory at binarisation: {result['peak_rss_bytes'] / 1024**2:.1f} MiB")
        print(f"Binary matrix: {result['packed']}")
        print(f"Preview image: {result['preview']}")
        print(f"Geometry: {result['geometry_file']} ({result['geometry']['status']})")
        if result['geometry']['status'] == 'not_estimated':
            print(f"Geometry warning: {result['geometry']['reason']}")
    print(f"Finished: {succeeded} processed, {failed} failed.")
    if failed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
