"""Store the three strongest peaks of each local MGF spectrum in a private CSV."""
from __future__ import annotations

import argparse
import csv
import heapq
import math
import time
from pathlib import Path


def compress_library(input_file: Path, output_file: Path) -> dict:
    """Stream an MGF, retaining three positive finite peaks per SMILES record."""
    if input_file.resolve() == output_file.resolve():
        raise ValueError('input and output must be different files')
    started = time.perf_counter()
    processed = saved = skipped = 0
    smiles = ''
    peaks = []
    inside = False
    output_file.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with input_file.open('r', encoding='utf-8', errors='replace') as source, \
            output_file.open('w', newline='', encoding='utf-8') as output:
        writer = csv.writer(output)
        writer.writerow(['SMILES', 'mz_1', 'intensity_1', 'mz_2', 'intensity_2', 'mz_3', 'intensity_3'])
        for line in source:
            line = line.strip()
            if line.upper() == 'BEGIN IONS':
                smiles, peaks, inside = '', [], True
                continue
            if not inside:
                continue
            if line.upper() == 'END IONS':
                processed += 1
                inside = False
                if smiles and len(peaks) == 3:
                    top_peaks = sorted(peaks, reverse=True)
                    maximum = top_peaks[0][0]
                    row = [smiles]
                    for intensity, mz in top_peaks:
                        row.extend([mz, round(intensity / maximum * 100, 4)])
                    writer.writerow(row)
                    saved += 1
                else:
                    skipped += 1
                if processed % 1000 == 0:
                    output.flush()
                    print(f'Processed: {processed:,} | Saved: {saved:,} | Skipped: {skipped:,}', flush=True)
                continue
            if line.upper().startswith('SMILES='):
                smiles = line.split('=', 1)[1].strip()
                continue
            if '=' in line:
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                mz, intensity = float(parts[0]), float(parts[1])
            except ValueError:
                continue
            if not (math.isfinite(mz) and math.isfinite(intensity) and mz > 0 and intensity > 0):
                continue
            peak = (intensity, mz)
            if len(peaks) < 3:
                heapq.heappush(peaks, peak)
            elif peak > peaks[0]:
                heapq.heapreplace(peaks, peak)
    return {'processed': processed, 'saved': saved, 'skipped': skipped,
            'elapsed_seconds': time.perf_counter() - started,
            'input_bytes': input_file.stat().st_size, 'output_bytes': output_file.stat().st_size}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path('data/ms_database/library.mgf'))
    parser.add_argument('--output', type=Path, default=Path('cache/library_top3.csv'))
    args = parser.parse_args()
    # Library-derived outputs must remain inside an ignored private directory.
    destination = args.output.resolve()
    private_roots = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs', 'data')]
    if not any(root in destination.parents for root in private_roots):
        parser.error('output must be inside data/, cache/ or outputs/')
    try:
        stats = compress_library(args.input, args.output)
    except (OSError, ValueError) as error:
        parser.exit(2, f'Error: {error}\n')
    print('\nCOMPRESSION COMPLETE')
    print(f"Spectra processed: {stats['processed']:,}")
    print(f"Spectra saved: {stats['saved']:,}")
    print(f"Spectra skipped: {stats['skipped']:,}")
    print(f"Time: {stats['elapsed_seconds']:.2f} seconds")
    print(f'Output: {destination}')
    print(f"Original: {stats['input_bytes'] / 1e6:.2f} MB")
    print(f"Compressed: {stats['output_bytes'] / 1e6:.2f} MB")
    if stats['input_bytes']:
        print(f"Size reduction: {100 * (1 - stats['output_bytes'] / stats['input_bytes']):.2f}%")


if __name__ == '__main__':
    main()
