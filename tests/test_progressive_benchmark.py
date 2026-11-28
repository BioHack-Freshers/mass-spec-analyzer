"""Validate the benchmark only on small, invented local MGF files."""
from __future__ import annotations

import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from spectral_matching.benchmark import (
    Noise, PROFILES, _digest, _signature, build_queries, damage, evaluate_queries,
    select_by_tuning, stratified_metrics,
)
from spectral_matching.progressive_search import Settings
from spectral_matching.reference_index import ReferenceIndex


def fixture(path: Path, seed: int = 2026) -> None:
    keys = {0: [], 1: []}
    for length in range(1, 30):
        key = 'C' * length
        bucket = _digest(seed, key)[0] & 1
        if len(keys[bucket]) < 2:
            keys[bucket].append(key)
        if all(len(values) == 2 for values in keys.values()):
            break
    with path.open('w', encoding='utf-8') as stream:
        for i, key in enumerate(keys[0] + keys[1]):
            mass = 100. + 100*i
            for name, values in [('original', (100, 80, 60, 40)), ('duplicate', (50, 40, 30, 20)),
                                 ('different', (100, 77, 59, 35))]:
                masses = [mass, mass+10, mass+20, mass+30+(name == 'different')]
                stream.write(f'BEGIN IONS\nTITLE={name}-{i}\nSMILES={key}\n')
                stream.writelines(f'{mz} {value}\n' for mz, value in zip(masses, values))
                stream.write('END IONS\n')


class BenchmarkTests(unittest.TestCase):
    def test_damage_is_seeded_and_leaves_true_detection_failures_empty(self):
        peaks = ((100., 100.), (150., 30.), (220., 1.))
        self.assertEqual(damage(peaks, Noise(missing=1), random.Random(7)), ())
        changed = damage(peaks, Noise(weak_floor=.02, mass_offset=.03, detection_limit=1), random.Random(7))
        self.assertEqual(changed, ((100.03, 100.),))
        many = tuple((100.+i, 32.-i) for i in range(20))
        self.assertEqual(damage(many, PROFILES['mixed'], random.Random(3)),
                         damage(many, PROFILES['mixed'], random.Random(3)))
        self.assertLessEqual(len(damage(many, PROFILES['sparse'], random.Random(3))), 3)

    def test_split_and_controls_exclude_query_record_or_structure(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / 'invented.mgf'
            fixture(path)
            with ReferenceIndex(path, root / 'index.sqlite3') as index:
                simplified = root / 'fingerprints.csv'
                index.write_simplified(simplified)
                queries, counts = build_queries(index, seed=2026, tuning_molecules=2, evaluation_molecules=2,
                                                cross_molecules=2, profiles=('clean',), canonicalize=False)
                self.assertEqual(counts['queries'], 12)
                self.assertFalse({q.structure_key for q in queries if q.split == 'tuning'} &
                                 {q.structure_key for q in queries if q.split == 'evaluation'})
                records = list(index.iter_records())
                for query in queries:
                    if query.mode == 'different_reference':
                        source = next(r for r in records if r.byte_offset == query.source_offset)
                        signature = _signature(index.get_peaks(source))
                        same = {r.byte_offset for r in records if r.smiles == source.smiles and
                                _signature(index.get_peaks(r)) == signature}
                        self.assertEqual(set(query.excluded_offsets), same)
                rows, _ = evaluate_queries(index, simplified, queries, Settings(canonicalize=False, conservative=True))
            metrics = stratified_metrics(rows)
            self.assertEqual(metrics['exact:clean']['top_1_accuracy'], 1.0)
            self.assertEqual(metrics['different_reference:clean']['top_1_accuracy'], 1.0)
            self.assertEqual(metrics['absent:clean']['false_accept_rate_on_absent'], 0.0)
            self.assertTrue(all(row['true_rank'] is None for row in rows if row['mode'] == 'absent'))

    def test_higher_accuracy_is_selected_before_better_similarity(self):
        weaker = {'config_id': 'trial-1', 'metrics': {'overall': {
            'top_1_accuracy': .4, 'top_5_accuracy': 1., 'top_10_accuracy': 1.,
            'false_accept_rate_on_absent': 0., 'mean_similarity': 100.}}}
        stronger = {'config_id': 'trial-2', 'metrics': {'overall': {
            'top_1_accuracy': .8, 'top_5_accuracy': 1., 'top_10_accuracy': 1.,
            'false_accept_rate_on_absent': 0., 'mean_similarity': 50.}}}
        self.assertEqual(select_by_tuning([weaker, stronger])['config_id'], 'trial-2')
        stronger['metrics']['overall']['false_accept_rate_on_absent'] = .3
        self.assertEqual(select_by_tuning([weaker, stronger], max_absent_false_accept=.1)['config_id'], 'trial-1')

    def test_tiny_cli_writes_measured_held_out_results(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            mgf = root / 'invented.mgf'
            fixture(mgf)
            output = root / 'benchmark'
            script = Path(__file__).resolve().parents[1] / 'benchmark_spectral_match.py'
            subprocess.run([
                sys.executable, str(script), '--reference', str(mgf), '--output', str(output),
                '--exact-smiles', '--tuning-molecules', '1', '--evaluation-molecules', '1',
                '--cross-molecules', '1', '--profiles', 'clean', '--models', 'cosine,combined_penalty',
                '--tolerances', '0.1', '--shortlists', '10:5:3:2',
            ], check=True, capture_output=True, text=True, timeout=15)
            report = json.loads((output / 'benchmark_summary.json').read_text())
            self.assertEqual(len(report['tuning_results']), 2)
            self.assertEqual(report['held_out_metrics']['exact:clean']['top_1_accuracy'], 1.)
            self.assertEqual(report['held_out_metrics']['absent:clean']['false_accept_rate_on_absent'], 0.)
            self.assertTrue((output / 'held_out_predictions.csv').is_file())
            query = root / 'peaks.csv'
            query.write_text('Spectrum ID,m/z,Relative intensity\n0001a,100,100\n0001a,110,80\n'
                             '0001a,120,60\n0001a,130,40\n')
            matcher = script.with_name('progressive_spectral_match.py')
            run_output = root / 'matched'
            args = [sys.executable, str(matcher), '--experimental', str(query), '--simplified',
                    str(output / 'indexed_reference_fingerprints.csv'), '--reference', str(mgf),
                    '--output', str(run_output), '--benchmark-summary', str(output / 'benchmark_summary.json')]
            subprocess.run(args, check=True, capture_output=True, text=True, timeout=15)
            config = json.loads((run_output / 'run_config.json').read_text())
            self.assertEqual(config['settings'], report['selected_configuration']['settings'])
