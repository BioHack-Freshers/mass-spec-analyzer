"""Rank extracted spectra against ONE three-peak reference, entirely locally.

Cosine similarity is computed on one-to-one m/z alignments. All unmatched
peaks remain in the vector norms. The output contains library-derived data and
must remain under a private ignored cache/ or outputs/ directory.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path
import re


def _number(value: str, label: str, *, positive: bool = False) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f'invalid {label}: {value!r}') from None
    if not math.isfinite(number) or (number <= 0 if positive else number < 0):
        raise ValueError(f'invalid {label}: {value!r}')
    return number


def read_reference(path: Path, row_index: int = 0) -> tuple[str, list[tuple[float, float]]]:
    if row_index < 0:
        raise ValueError('reference row index must be non-negative')
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        required = {'SMILES', *(f'{name}_{i}' for i in range(1, 4) for name in ('mz', 'intensity'))}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError('reference CSV lacks SMILES or three m/z and intensity columns')
        for index, row in enumerate(reader):
            if index == row_index:
                smiles = row['SMILES'].strip()
                if not smiles:
                    raise ValueError('selected reference has empty SMILES')
                peaks = [(_number(row[f'mz_{i}'], 'reference m/z', positive=True),
                          _number(row[f'intensity_{i}'], 'reference intensity')) for i in range(1, 4)]
                if not any(intensity > 0 for _, intensity in peaks):
                    raise ValueError('reference has no positive peak intensities')
                return smiles, peaks
    raise ValueError(f'reference row {row_index} does not exist')


def read_spectra(path: Path) -> dict[str, list[tuple[float, float]]]:
    spectra: dict[str, list[tuple[float, float]]] = {}
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        required = {'Spectrum ID', 'm/z', 'Relative intensity'}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError('experimental CSV requires Spectrum ID, m/z, Relative intensity')
        for line, row in enumerate(reader, start=2):
            identifier = row['Spectrum ID'].strip()
            if not identifier:
                raise ValueError(f'empty spectrum ID on line {line}')
            try:
                mz = _number(row['m/z'], 'experimental m/z', positive=True)
                intensity = _number(row['Relative intensity'], 'experimental intensity')
            except ValueError as error:
                raise ValueError(f'line {line}: {error}') from error
            spectra.setdefault(identifier, []).append((mz, intensity))
    if not spectra:
        raise ValueError('experimental spectrum CSV is empty')
    return spectra


def match_spectrum(reference: list[tuple[float, float]], experiment: list[tuple[float, float]],
                   tolerance_da: float = .1) -> dict:
    """Maximise intensity dot product among one-to-one pairs within tolerance.

    Dynamic programming over the reference-peak bitmask ensures no reference
    or experimental peak can be reused. Norms include every input peak.
    """
    if not math.isfinite(tolerance_da) or tolerance_da < 0:
        raise ValueError('tolerance must be finite and non-negative')
    if not reference or len(reference) > 12:
        raise ValueError('expected between 1 and 12 reference peaks')
    if any(not math.isfinite(mz) or mz <= 0 or not math.isfinite(intensity) or intensity < 0
           for mz, intensity in reference + experiment):
        raise ValueError('peaks must have positive finite m/z and nonnegative finite intensity')
    # Each state stores maximum dot product and pairs (reference index, exp index).
    states = {0: (0.0, ())}
    for j, (mz, intensity) in enumerate(experiment):
        updated = dict(states)
        for bits, (dot, pairs) in states.items():
            for i, (ref_mz, ref_intensity) in enumerate(reference):
                if bits & (1 << i) or abs(mz - ref_mz) > tolerance_da:
                    continue
                new_bits = bits | (1 << i)
                proposal = dot + ref_intensity * intensity
                # A zero-intensity alignment is not a meaningful matched peak.
                if ref_intensity <= 0 or intensity <= 0:
                    continue
                if new_bits not in updated or proposal > updated[new_bits][0]:
                    updated[new_bits] = (proposal, pairs + ((i, j),))
        states = updated
    dot, pairs = max(states.values(), key=lambda s: (s[0], len(s[1])))
    norm_ref = math.hypot(*(intensity for _, intensity in reference))
    norm_exp = math.hypot(*(intensity for _, intensity in experiment))
    similarity = 100 * dot / (norm_ref * norm_exp) if norm_ref and norm_exp else 0.0
    # Correct only floating-point overshoot of a mathematically bounded score.
    if 100 < similarity < 100 + 1e-10:
        similarity = 100.0
    matched = [{'reference_mz': reference[i][0], 'experimental_mz': experiment[j][0],
                'error_da': experiment[j][0] - reference[i][0],
                'reference_intensity': reference[i][1], 'experimental_intensity': experiment[j][1]}
               for i, j in sorted(pairs)]
    return {'similarity_percent': similarity, 'matched_peaks': len(pairs), 'matches': matched}


def image_lookup(folder: Path) -> dict[str, list[str]]:
    lookup: dict[str, list[str]] = {}
    if folder.is_dir():
        for path in sorted(folder.iterdir()):
            if path.is_file() and path.suffix.lower() in {'.png', '.jpg', '.jpeg'}:
                lookup.setdefault(path.stem, []).append(path.name)
    return lookup


def run(reference_path: Path, spectra_path: Path, output_path: Path, *, row_index: int = 0,
        tolerance_da: float = .1, image_folder: Path = Path('data/spectra_images')) -> dict:
    destination = output_path.resolve()
    roots = [(Path.cwd() / p).resolve() for p in ('cache', 'outputs', 'data')]
    if not any(root in destination.parents for root in roots):
        raise ValueError('output must be inside private data/, cache/ or outputs/')
    if destination in {reference_path.resolve(), spectra_path.resolve()}:
        raise ValueError('output must not overwrite an input')
    smiles, reference = read_reference(reference_path, row_index)
    spectra = read_spectra(spectra_path)
    lookup = image_lookup(image_folder)
    results = []
    for identifier, experiment in spectra.items():
        match = match_spectrum(reference, experiment, tolerance_da)
        # Panel identifiers like 0578a refer to the base image 0578.
        images = lookup.get(identifier, [])
        if not images and re.fullmatch(r'\d+[a-z]', identifier):
            images = lookup.get(identifier[:-1], [])
        results.append({'spectrum_id': identifier, 'image': '; '.join(images),
                        'similarity_percent': match['similarity_percent'],
                        'matched_peaks': match['matched_peaks'],
                        'experimental_peak_count': len(experiment),
                        'matched_pairs': '; '.join(
                            f"{p['reference_mz']:.6f}→{p['experimental_mz']:.6f} (Δ={p['error_da']:+.6f})"
                            for p in match['matches'])})
    results.sort(key=lambda r: (-r['similarity_percent'], -r['matched_peaks'], r['spectrum_id']))
    output_path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    # Avoid silently destroying an earlier result.
    fd = os.open(output_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    fields = ['rank', 'reference_smiles', 'spectrum_id', 'image', 'similarity_percent', 'matched_peaks',
              'experimental_peak_count', 'matched_pairs']
    with os.fdopen(fd, 'w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields); writer.writeheader()
        for rank, item in enumerate(results, 1):
            writer.writerow({'rank': rank, 'reference_smiles': smiles, **item})
    return {'reference_smiles': smiles, 'reference_peaks': reference,
            'spectra_compared': len(results), 'best': results[0], 'output': str(destination)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, default=Path('cache/library_top3.csv'))
    parser.add_argument('--spectra', type=Path, default=Path('cache/stage5_results/experimental_combined_v2/combined_spectra.csv'))
    parser.add_argument('--output', type=Path, default=Path('cache/single_reference_match.csv'))
    parser.add_argument('--images', type=Path, default=Path('data/spectra_images'))
    parser.add_argument('--row', type=int, default=0, help='zero-based reference data row')
    parser.add_argument('--tolerance-da', type=float, default=.1, help='absolute m/z tolerance in Da (default 0.1)')
    args = parser.parse_args()
    try:
        result = run(args.reference, args.spectra, args.output, row_index=args.row,
                     tolerance_da=args.tolerance_da, image_folder=args.images)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(2, f'Error: {error}\n')
    print(f"Reference row {args.row}: {result['reference_smiles']}")
    print(f"Reference peaks (m/z, intensity): {result['reference_peaks']}")
    print(f"Spectra compared: {result['spectra_compared']}")
    best = result['best']
    print(f"Top candidate: {best['spectrum_id']} ({best['image'] or 'image not found'}), "
          f"similarity {best['similarity_percent']:.2f}%, matched {best['matched_peaks']}/3")
    print(f"Ranked candidates: {result['output']}")
    print('Similarity is a cosine score, not a probability or proof of identity.')
    if best['matched_peaks'] == 0:
        print('No peaks matched within the selected tolerance; there is no supported top candidate.')


if __name__ == '__main__':
    main()
