#!/usr/bin/env python3
"""Run a local, ground-truth benchmark of progressive mass spectrum matching."""
from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

from spectral_matching.benchmark import (
    PROFILES, Query, build_queries, evaluate_queries, peak_rss_mib,
    select_by_tuning, stratified_metrics, write_rows,
)
from spectral_matching.progressive_search import Settings
from spectral_matching.reference_index import ReferenceIndex
from spectral_matching.similarity import MODELS

ROOT = Path(__file__).resolve().parent


def _private(path: Path) -> Path:
    destination = path.expanduser().resolve()
    if destination == ROOT or ROOT in destination.parents:
        if not any((ROOT / name) in destination.parents for name in ('cache', 'outputs')):
            raise ValueError('project-local benchmark files must be inside cache/ or outputs/')
    return destination


def _json(path: Path, value: object) -> None:
    with path.open('x', encoding='utf-8') as stream:
        json.dump(value, stream, ensure_ascii=False, allow_nan=False, indent=2)
        stream.write('\n')
    path.chmod(0o600)


def _parts(text: str) -> tuple[str, ...]:
    return tuple(dict.fromkeys(part.strip() for part in text.split(',') if part.strip()))


def _grid(args: argparse.Namespace) -> list[Settings]:
    models = _parts(args.models)
    if not models or any(model not in MODELS for model in models):
        raise ValueError(f'choose models from {", ".join(MODELS)}')
    tolerances = tuple((float(value), None) for value in _parts(args.tolerances))
    tolerances += tuple((0.1, float(value)) for value in _parts(args.ppm))
    if not tolerances:
        raise ValueError('provide at least one absolute or ppm tolerance')
    alphas = tuple(float(value) for value in _parts(args.alphas))
    if not alphas or any(value not in (0, .25, .5, .75, 1) for value in alphas):
        raise ValueError('choose alpha values from 0,0.25,0.5,0.75,1')
    progression = []
    for profile in args.shortlists.split(';'):
        sizes = tuple(int(val) for val in profile.split(':'))
        if len(sizes) != 4 or any(count < 1 for count in sizes) or any(a < b for a, b in zip(sizes, sizes[1:])):
            raise ValueError('each shortlist profile needs four non-increasing positive counts')
        progression.append(tuple(zip((3, 5, 10, 15), sizes)))
    return [Settings(model=model, tolerance=absolute, ppm=ppm, alpha=alpha,
                     progression=stages, conservative=not args.progressive_only,
                     canonicalize=not args.exact_smiles if args.exact_smiles else None,
                     metadata_policy=args.metadata_policy,
                     penalty_peaks=args.penalty_peaks, sparse_peaks=args.sparse_peaks)
            for model, (absolute, ppm), stages in product(models, tolerances, progression)
            for alpha in ((1.0,) if model in ('cosine', 'legacy_weighted') else (.5,) if model == 'sqrt_cosine' else alphas)]


def _worker(input_path: Path, result_path: Path) -> None:
    started = time.perf_counter()
    job = json.loads(input_path.read_text(encoding='utf-8'))
    config = dict(job['settings'])
    config['progression'] = tuple(tuple(pair) for pair in config['progression'])
    for key in ('screen_weights', 'final_weights', 'combined_weights'):
        if key in config:
            config[key] = tuple(config[key])
    settings = Settings(**config)
    queries = [Query(**{**row, 'peaks': tuple(tuple(peak) for peak in row['peaks']),
                        'excluded_offsets': tuple(row['excluded_offsets'])}) for row in
               json.loads(Path(job['queries']).read_text(encoding='utf-8'))]
    with ReferenceIndex(Path(job['reference']), Path(job['index'])) as index:
        if index.source_sha256 != job['source_sha256']:
            raise ValueError('reference MGF changed after benchmark sampling')
        rows, resource = evaluate_queries(index, Path(job['fingerprints']), queries, settings,
                                          notify=lambda message: print(message, flush=True))
    resource['seconds_with_index_open'] = time.perf_counter() - started
    resource['peak_process_rss_mib'] = peak_rss_mib()
    _json(result_path, {'rows': rows, 'resource': resource})


def _evaluate(base: dict, query_file: Path, settings: dict, directory: Path) -> tuple[list[dict], dict]:
    """Run one foreground worker so the memory high-water mark is isolated."""
    with TemporaryDirectory(prefix='.run-', dir=directory) as temp:
        root = Path(temp)
        input_file, output_file = root / 'job.json', root / 'metrics.json'
        _json(input_file, {**base, 'queries': str(query_file), 'settings': settings})
        subprocess.run([sys.executable, str(Path(__file__).resolve()), '--_worker',
                        str(input_file), str(output_file)], check=True)
        result = json.loads(output_file.read_text(encoding='utf-8'))
    return result['rows'], result['resource']


def _flatten(config_id: str, settings: dict, metrics: dict, resource: dict) -> list[dict]:
    return [{'Configuration': config_id, 'Model': settings['model'], 'Alpha': settings['alpha'],
             'Tolerance (m/z)': settings['tolerance'] if settings['ppm'] is None else None,
             'Tolerance (ppm)': settings['ppm'], 'Progression': settings['progression'],
             'Conservative full ranking': settings['conservative'], 'Stratum': stratum,
             **values, **resource}
            for stratum, values in metrics.items()]


def run_benchmark(args: argparse.Namespace) -> None:
    started = time.perf_counter()
    reference = args.reference.expanduser().resolve(strict=True)
    output = _private(args.output)
    sqlite = _private(args.index) if args.index else output / 'reference.sqlite3'
    configs = _grid(args)
    profiles = _parts(args.profiles)
    if not profiles or any(profile not in PROFILES for profile in profiles):
        raise ValueError(f'choose profiles from {", ".join(PROFILES)}')
    if args.tuning_molecules < 1 or args.evaluation_molecules < 1 or args.cross_molecules < 0:
        raise ValueError('both splits need at least one exact molecule and a nonnegative cross count')
    if args.max_absent_false_accept is not None and not 0 <= args.max_absent_false_accept <= 1:
        raise ValueError('absent-control false-accept limit must be between zero and one')
    output.mkdir(parents=True, mode=0o700, exist_ok=False)
    fingerprints = output / 'indexed_reference_fingerprints.csv'
    if sqlite in {fingerprints, reference}:
        raise ValueError('the SQLite index, reference and generated fingerprints need separate paths')
    with ReferenceIndex(reference, sqlite, progress=lambda count: print(f'Indexed {count:,} MGF records', flush=True)) as index:
        count = index.write_simplified(fingerprints)
        queries, sampling = build_queries(
            index, seed=args.seed, tuning_molecules=args.tuning_molecules,
            evaluation_molecules=args.evaluation_molecules, cross_molecules=args.cross_molecules,
            profiles=profiles, canonicalize=configs[0].canonicalize, include_metadata=args.with_metadata,
            working_dir=output,
        )
        base = {'reference': str(reference), 'index': str(sqlite), 'fingerprints': str(fingerprints),
                'source_sha256': index.source_sha256}
    print(f'Prepared {len(queries):,} queries from the MGF. Testing {len(configs)} tuning configurations.', flush=True)
    for split in ('tuning', 'evaluation'):
        actual_cross = sampling['molecules_by_mode'][split]['different_reference']
        expected_exact = args.tuning_molecules if split == 'tuning' else args.evaluation_molecules
        actual_exact = sampling['molecules_by_mode'][split]['exact']
        if actual_exact < expected_exact or actual_cross < args.cross_molecules:
            print(f'{split}: only {actual_exact} exact and {actual_cross} different-reference molecules were available.', flush=True)
    tune_file = output / 'tuning_queries.json'
    eval_file = output / 'held_out_queries.json'
    _json(tune_file, [asdict(query) for query in queries if query.split == 'tuning'])
    _json(eval_file, [asdict(query) for query in queries if query.split == 'evaluation'])
    trials, metrics_rows = [], []
    for index, settings in enumerate(configs, 1):
        config_id = f'trial-{index:03d}'
        tolerance = f'{settings.ppm:g} ppm' if settings.ppm is not None else f'{settings.tolerance:g} m/z'
        print(f'[{index}/{len(configs)}] Tuning {settings.model}, {tolerance}, {settings.progression}', flush=True)
        settings_dict = asdict(settings)
        rows, resources = _evaluate(base, tune_file, settings_dict, output)
        metrics = stratified_metrics(rows)
        record = {'config_id': config_id, 'settings': settings_dict, 'metrics': metrics, 'resource': resources}
        trials.append(record)
        metrics_rows.extend(_flatten(config_id, settings_dict, metrics, resources))
        # Keep completed trials if the terminal run is interrupted.
        _json(output / f'{config_id}-tuning.json', record)
    write_rows(output / 'tuning_metrics.csv', metrics_rows)
    winner = select_by_tuning(trials, max_absent_false_accept=args.max_absent_false_accept)
    print(f"Elected {winner['config_id']} by tuning Top-1 accuracy. Scoring held-out queries once.", flush=True)
    held_out_rows, resources = _evaluate(base, eval_file, winner['settings'], output)
    held_out = stratified_metrics(held_out_rows)
    write_rows(output / 'held_out_metrics.csv', _flatten(winner['config_id'], winner['settings'], held_out, resources))
    write_rows(output / 'held_out_predictions.csv', held_out_rows)
    summary = {
        'reference_indexed_fingerprints': count, 'source_sha256': base['source_sha256'],
        'seed': args.seed, 'noise_profiles': {name: asdict(PROFILES[name]) for name in profiles},
        'sampling': sampling, 'used_reference_metadata': args.with_metadata,
        'max_absent_false_accept': args.max_absent_false_accept,
        'tuning_results': trials, 'selected_configuration': winner,
        'held_out_metrics': held_out, 'held_out_resource': resources,
        'benchmark_seconds': time.perf_counter() - started,
        'driver_peak_rss_mib': peak_rss_mib(),
        'interpretation': {
            'selection': 'Highest tuning Top-1 identity accuracy; then lowest absent-control false-accept rate, then highest Top-5 and Top-10 accuracy.',
            'top_k': 'Recall across all present queries after scoring available finalists. Check max_final_candidates and mean_final_candidates; Top-50 cannot distinguish ranks beyond the finalists actually scored.',
            'survival': 'Fraction of present queries whose true structure was retained at each stage. In conservative mode a structure lost in intermediate pruning can return for full scoring.',
            'false_identification_rate': 'Incorrect accepted assignments divided by all accepted assignments; Strong and Preliminary candidates count as accepted.',
            'false_accept_rate_on_absent': 'Fraction of absent controls assigned a Strong or Preliminary candidate, regardless of score.',
            'limits': 'Controlled perturbations of local reference peaks, not validation on independently measured experimental spectra. Tuning and evaluation query identities are disjoint; both search the same reference library subject to mode-specific exclusions.',
        },
    }
    _json(output / 'benchmark_summary.json', summary)
    print(f'Held-out summary: {output / "benchmark_summary.json"}', flush=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, help='local full reference MGF')
    parser.add_argument('--output', type=Path, help='new private directory, e.g. cache/matching_benchmark')
    parser.add_argument('--index', type=Path, help='optional reusable SQLite reference index')
    parser.add_argument('--seed', type=int, default=2026)
    parser.add_argument('--tuning-molecules', type=int, default=12)
    parser.add_argument('--evaluation-molecules', type=int, default=12)
    parser.add_argument('--cross-molecules', type=int, default=8, help='different-reference molecules requested per split')
    parser.add_argument('--profiles', default='clean,mixed,sparse')
    parser.add_argument('--models', default=','.join(MODELS))
    parser.add_argument('--tolerances', default='0.1,0.25', help='comma-separated absolute tolerances; use an empty value for ppm-only')
    parser.add_argument('--ppm', default='', help='optional comma-separated ppm tolerances to compare')
    parser.add_argument('--alphas', default='0.5', help='comma-separated power transforms for the configurable models')
    parser.add_argument('--shortlists', default='200:100:50:20;100:50:25:10',
                        help='semicolon-separated profiles, each giving 3:5:10:15-stage retention counts')
    parser.add_argument('--progressive-only', action='store_true', help='score only surviving finalists, shortening the top-k ranking')
    parser.add_argument('--metadata-policy', choices=('reject', 'flag'), default='reject')
    parser.add_argument('--with-metadata', action='store_true', help='copy known precursor and ion metadata into simulated queries')
    parser.add_argument('--exact-smiles', action='store_true', help='use exact SMILES instead of automatic RDKit canonicalization')
    parser.add_argument('--penalty-peaks', type=int, default=5)
    parser.add_argument('--sparse-peaks', type=int, default=3)
    parser.add_argument('--max-absent-false-accept', type=float,
                        help='optional tuning gate (fraction between 0 and 1)')
    parser.add_argument('--_worker', type=Path, nargs=2, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    try:
        if args._worker:
            _worker(*args._worker)
        else:
            if not (args.reference and args.output):
                parser.error('provide --reference and --output to run the benchmark')
            run_benchmark(args)
    except KeyboardInterrupt:
        print('Benchmark interrupted. Completed tuning trial JSON files are retained.', file=sys.stderr)
        return 130
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(2, f'Benchmark error: {error}\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
