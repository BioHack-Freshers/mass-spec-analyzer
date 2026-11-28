"""Three-peak experimental matching with coverage, mass accuracy and intensity.

Mass alignment quality is max(0, 1 - absolute mass error / tolerance). At zero
mass tolerance, exactly matching masses receive quality 1. Unmatched reference
peaks contribute zero to mass quality and to the aligned intensity vector.
"""
from __future__ import annotations

import math


def score_spectrum(reference: list[tuple[float, float]],
                   experiment: list[tuple[float, float]],
                   tolerance_da: float = 0.1) -> dict:
    """Find the best one-to-one alignment and return weighted score details.

    Reference and experiment contain (m/z, intensity) tuples. Every combination
    of eligible one-to-one matches is considered so alignment maximizes the
    requested weighted score, including its nonlinear intensity component.
    """
    if len(reference) != 3:
        raise ValueError('reference must contain exactly three peaks')
    if not math.isfinite(tolerance_da) or tolerance_da < 0:
        raise ValueError('tolerance must be finite and nonnegative')
    for mz, intensity in list(reference) + list(experiment):
        if not math.isfinite(mz) or mz <= 0 or not math.isfinite(intensity) or intensity < 0:
            raise ValueError('m/z must be positive and intensity nonnegative, both finite')
    ref_norm = math.hypot(*(intensity for _, intensity in reference))
    if ref_norm == 0:
        raise ValueError('reference intensities must not all be zero')
    choices = []
    for ref_mz, _ in reference:
        candidates = [(j, abs(mz-ref_mz)) for j, (mz, intensity) in enumerate(experiment)
                      if intensity > 0 and abs(mz-ref_mz) <= tolerance_da]
        choices.append(candidates)
    best = None
    three_match_possible = False
    assignment = [None, None, None]

    def visit(i: int, used: set[int]) -> None:
        nonlocal best, three_match_possible
        if i < 3:
            assignment[i] = None
            visit(i+1, used)
            for j, error in choices[i]:
                if j in used:
                    continue
                assignment[i] = (j, error)
                used.add(j)
                visit(i+1, used)
                used.remove(j)
            assignment[i] = None
            return
        count = sum(item is not None for item in assignment)
        if count == 3:
            three_match_possible = True
        coverage = count / 3
        mass = sum((1.0 if tolerance_da == 0 else max(0.0, 1 - item[1] / tolerance_da))
                   for item in assignment if item is not None) / 3
        aligned = [experiment[item[0]][1] if item is not None else 0.0 for item in assignment]
        aligned_norm = math.hypot(*aligned)
        dot = sum(reference[k][1] * aligned[k] for k in range(3))
        intensity = dot / (ref_norm * aligned_norm) if aligned_norm else 0.0
        intensity = min(1.0, max(0.0, intensity))
        score = 100.0 * (.60 * coverage + .20 * mass + .20 * intensity * coverage)
        error_total = sum(item[1] for item in assignment if item is not None)
        key = (score, count, -error_total)
        if best is None or key > best[0]:
            best = (key, tuple(assignment), coverage, mass, intensity)

    visit(0, set())
    _, selected, coverage, mass, intensity = best
    matches = []
    for i, item in enumerate(selected):
        if item is None:
            emz = eintensity = error = None
        else:
            j, error = item
            emz, eintensity = experiment[j]
        matches.append({'reference_mz': reference[i][0], 'reference_intensity': reference[i][1],
                        'experimental_mz': emz, 'experimental_intensity': eintensity,
                        'absolute_mass_error': error})
    return {'similarity_percent': best[0][0], 'matched_peaks': best[0][1],
            'coverage': coverage, 'mass_accuracy': mass,
            'intensity_similarity': intensity, 'three_match_possible': three_match_possible, 'matches': matches}


def run_comparison(reference_path, spectra_path, output_dir, *, row_index=0,
                   tolerances=(0.05, 0.1, 0.25, 0.5, 1.0),
                   selected=('0555', '0490', '0475', '0679', '0012', '1208', '1326')):
    """Compare one reference against all spectra and write private CSV + JSON."""
    import csv
    import json
    import os
    from pathlib import Path
    from biohack.single_reference_match import read_reference, read_spectra, match_spectrum

    reference_path, spectra_path, output_dir = map(Path, (reference_path, spectra_path, output_dir))
    resolved = output_dir.resolve()
    roots = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs', 'data')]
    if not any(root in resolved.parents for root in roots):
        raise ValueError('output folder must be in private data/, cache/ or outputs/')
    if output_dir.exists():
        raise FileExistsError('output folder already exists')
    smiles, reference = read_reference(reference_path, row_index)
    spectra = read_spectra(spectra_path)
    if len(set(tolerances)) != len(tolerances):
        raise ValueError('tolerances must be distinct')
    if any(not math.isfinite(t) or t < 0 for t in tolerances):
        raise ValueError('tolerances must be finite and nonnegative')
    summary = {'reference_row': row_index, 'reference_smiles': smiles,
               'reference_peaks': reference, 'reference_input': str(reference_path.resolve()),
               'experimental_input': str(spectra_path.resolve()),
               'spectra': len(spectra), 'peak_rows': sum(map(len, spectra.values())),
               'mass_alignment_definition': '1 - absolute error / tolerance for matched peaks; 0 for unmatched',
               'tolerances': {}}
    output_dir.mkdir(parents=True, mode=0o700)
    for tol in tolerances:
        rank = []
        details = {}
        for identifier, experiment in spectra.items():
            result = score_spectrum(reference, experiment, tol)
            rank.append((identifier, result))
            if identifier in selected:
                result['original_similarity_percent'] = match_spectrum(reference, experiment, tol)['similarity_percent']
                details[identifier] = result
        rank.sort(key=lambda item: (-item[1]['similarity_percent'], -item[1]['matched_peaks'], item[0]))
        filename = f'ranked_tolerance_{tol:g}.csv'
        fields = ['Spectrum ID', 'SMILES', 'Similarity (%)', 'Matched peaks',
                  'Mass accuracy', 'Intensity similarity', 'Rank']
        fd = os.open(output_dir / filename, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
        with os.fdopen(fd, 'w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=fields); writer.writeheader()
            for number, (identifier, result) in enumerate(rank, 1):
                writer.writerow({'Spectrum ID': identifier, 'SMILES': smiles,
                                 'Similarity (%)': result['similarity_percent'],
                                 'Matched peaks': result['matched_peaks'],
                                 'Mass accuracy': result['mass_accuracy'],
                                 'Intensity similarity': result['intensity_similarity'], 'Rank': number})
        for identifier in selected:
            if identifier not in details:
                details[identifier] = {'status': 'not present in experimental input'}
        count_all_three = sum(result['three_match_possible'] for _,result in rank)
        summary['tolerances'][str(tol)] = {'ranked_csv': str((output_dir/filename).resolve()),
                                            'all_three_count': count_all_three,
                                            'best': {'spectrum_id':rank[0][0], **rank[0][1]},
                                            'selected_candidates':details}
    fd = os.open(output_dir / 'summary.json', os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    with os.fdopen(fd, 'w', encoding='utf-8') as stream:
        json.dump(summary,stream,indent=2,allow_nan=False)
    return summary


def main():
    import argparse
    from pathlib import Path
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,default=Path('cache/library_top3.csv'))
    parser.add_argument('--spectra',type=Path,default=Path('cache/stage5_results/experimental_combined_v2/combined_spectra.csv'))
    parser.add_argument('--output-dir',type=Path,default=Path('cache/single_reference_revision'))
    parser.add_argument('--row',type=int,default=0)
    args=parser.parse_args()
    try: result=run_comparison(args.reference,args.spectra,args.output_dir,row_index=args.row)
    except (OSError,ValueError) as error: parser.exit(2,f'Error: {error}\n')
    print(f"Compared {result['spectra']} spectra, {result['peak_rows']} peak rows")
    for tolerance,details in result['tolerances'].items():
        best=details['best']
        print(f"tolerance={tolerance}: best={best['spectrum_id']} {best['similarity_percent']:.2f}%, "
              f"{best['matched_peaks']}/3, all-three={details['all_three_count']}")
    print(f'Private results folder: {args.output_dir.resolve()}')


if __name__ == '__main__':
    main()
