"""Invented inputs only, including the public command and an interrupted run."""
from __future__ import annotations

from contextlib import redirect_stdout
import csv
from dataclasses import asdict, replace
from io import StringIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from progressive_spectral_match import run
from spectral_matching.checkpoint import Checkpoint
from spectral_matching.input_loader import ExperimentalSpectrum, SimplifiedReference, load_experimental, iter_simplified
from spectral_matching.progressive_search import (
    ExperimentalIndex, Settings, compare_metadata, complete_reference_alternatives, refine_spectrum, screen_references,
)
from spectral_matching.reference_index import ReferenceIndex, ReferenceRecord
from spectral_matching.similarity import score_model


def invented(root: Path) -> tuple[Path, Path, Path]:
    experimental, simplified, mgf = (root / name for name in ('experiment panel.csv', 'fingerprints.csv', 'library.mgf'))
    peaks = [(100 + 10*i, 100 - 4*i) for i in range(18)]
    with experimental.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['Spectrum ID', 'm/z', 'Relative intensity'])
        for sid in ('0001a', '0002'):
            writer.writerows((sid, mz, intensity) for mz, intensity in peaks)
    with mgf.open('w') as stream:
        # Decoys share all three strongest peaks with the true spectrum.
        for i in range(9):
            variant = peaks[:3+i % 3] + [(500 + 10*j + i, 70 - 2*j) for j in range(12)]
            stream.write(f'BEGIN IONS\nTITLE=decoy-{i}\nSMILES={"C" * (i+1)}\n')
            stream.writelines(f'{mz} {value}\n' for mz, value in variant)
            stream.write('END IONS\n')
        stream.write('BEGIN IONS\nTITLE=correct\nSMILES=CO\n')
        stream.writelines(f'{mz} {value}\n' for mz, value in peaks)
        stream.write('END IONS\n')
    with ReferenceIndex(mgf, root / 'fixture.sqlite3') as index:
        index.write_simplified(simplified)
    return experimental, simplified, mgf


class ProgressiveTests(unittest.TestCase):
    def test_ten_candidates_and_exhaustive_benchmark(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            experimental, simplified, mgf = invented(root)
            spectra = load_experimental(experimental)
            selected = {sid: spectra[sid] for sid in ('0001a',)}
            exp = ExperimentalIndex(selected)
            experiment = selected['0001a']
            settings = Settings(progression=((3, 10), (5, 5), (10, 3), (15, 2)), extra_candidates=0)
            values = list(iter_simplified(simplified))
            for ref in values:
                indexed = exp.neighbors(ref.peaks, .1)
                direct = score_model(ref.peaks, experiment.peaks, screening=True)
                self.assertIn('0001a', indexed)
                filtered = score_model(ref.peaks, experiment.peaks, screening=True, neighbor_indices=indexed['0001a'])
                for key in ('score', 'coverage', 'mass_alignment', 'intensity_similarity', 'matched_peaks'):
                    self.assertAlmostEqual(filtered[key], direct[key])
            with Checkpoint(root / 'progress.sqlite3', {'sample': True}, resume=False) as checkpoint:
                shortlist = screen_references(values, exp, settings, checkpoint, lambda text: text)['0001a']
            with ReferenceIndex(mgf, root / 'fixture.sqlite3') as reference:
                progressive = refine_spectrum(experiment, shortlist, reference, settings)
                repeated = refine_spectrum(experiment, shortlist, reference, settings)
                exhaustive = sorted((score_model(reference.get_peaks(record), experiment.peaks)['score'],
                                     record.reference_id) for record in reference.iter_records())
                conservative = refine_spectrum(experiment, shortlist, reference,
                                               replace(settings, conservative=True))
            self.assertEqual(progressive, repeated)
            self.assertEqual([len(stage['retained']) for stage in progressive['history']], [10, 5, 3, 2, 2])
            self.assertEqual(progressive['best']['reference_id'], 'correct')
            self.assertEqual(exhaustive[-1][1], 'correct')
            self.assertAlmostEqual(progressive['best']['final']['score'], exhaustive[-1][0])
            self.assertAlmostEqual(exhaustive[-1][0], 100.)
            self.assertTrue(any(candidate['eliminated_stage'] is not None
                                and candidate['stage_scores']['3'] == progressive['best']['stage_scores']['3']
                                for candidate in progressive['candidates']))
            self.assertEqual(sum(c['final'] is not None for c in conservative['candidates']), 10)
            self.assertEqual(conservative['best']['reference_id'], 'correct')

    def test_interrupted_screen_and_refinement_resume_without_duplicate_rows(self):
        with TemporaryDirectory() as directory, redirect_stdout(StringIO()):
            root = Path(directory)
            experimental, simplified, mgf = invented(root)
            settings = Settings(extra_candidates=0)
            output = root / 'new run'
            unique = load_experimental(experimental)
            index = ExperimentalIndex(unique)
            values = list(iter_simplified(simplified))
            def fail_mid_screen():
                yield from values[:5]
                raise KeyboardInterrupt
            with Checkpoint(root / 'screen.sqlite3', asdict(settings), resume=False) as cp:
                with self.assertRaises(KeyboardInterrupt):
                    screen_references(fail_mid_screen(), index, settings, cp, lambda value: value, interval=3)
                self.assertEqual(cp.screen_state()[:2], (3, False))
            with Checkpoint(root / 'screen.sqlite3', asdict(settings), resume=True) as cp:
                resumed = screen_references(values, index, settings, cp, lambda value: value)
            with Checkpoint(root / 'fresh.sqlite3', asdict(settings), resume=False) as cp:
                fresh = screen_references(values, index, settings, cp, lambda value: value)
            self.assertEqual(resumed, fresh)

            def interrupt_second(spectrum, *args):
                if spectrum.spectrum_id == '0002':
                    raise KeyboardInterrupt
                return refine_spectrum(spectrum, *args)
            with patch('progressive_spectral_match.refine_spectrum', side_effect=interrupt_second):
                with self.assertRaises(KeyboardInterrupt):
                    run(experimental, simplified, mgf, output, all_spectra=True, settings=settings)
            files = run(experimental, simplified, mgf, output, all_spectra=True, settings=settings, resume=True)
            with files['best_molecular_matches.csv'].open(newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([row['Spectrum ID'] for row in rows], ['0001a', '0002'])
            self.assertTrue(all(row['SMILES'] == 'CO' for row in rows))

    def test_command_selects_one_and_resumes_from_saved_paths(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            experimental, simplified, mgf = invented(root)
            output = root / 'standalone result'
            command = [sys.executable, str(Path(__file__).resolve().parents[1] / 'progressive_spectral_match.py')]
            result = subprocess.run(command + ['--experimental', str(experimental), '--simplified', str(simplified),
                                               '--reference', str(mgf), '--output', str(output), '--spectrum-id', '0001a',
                                               '--html'], capture_output=True, text=True, check=True)
            self.assertIn('Selected 1 spectrum IDs', result.stdout)
            self.assertTrue((output / 'diagnostics/index.html').is_file())
            subprocess.run(command + ['--resume', '--output', str(output)], capture_output=True, text=True, check=True)
            with (output / 'best_molecular_matches.csv').open(newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([row['Spectrum ID'] for row in rows], ['0001a'])

    def test_score_settings_and_legacy_checkpoint_cannot_mix(self):
        with TemporaryDirectory() as directory, redirect_stdout(StringIO()):
            root = Path(directory)
            exp, simplified, mgf = invented(root)
            output = root / 'current'
            settings = Settings(extra_candidates=0)
            results = run(exp, simplified, mgf, output, settings=settings)
            before = results['best_molecular_matches.csv'].read_bytes()
            with self.assertRaisesRegex(ValueError, 'mathematical settings'):
                run(exp, simplified, mgf, output, settings=replace(settings, alpha=.75), resume=True)
            self.assertEqual(results['best_molecular_matches.csv'].read_bytes(), before)
            config = output / 'run_config.json'
            config.write_text(config.read_text().replace('"version": 2', '"version": 1'))
            with self.assertRaisesRegex(ValueError, 'older scoring'):
                run(exp, simplified, mgf, output, settings=settings, resume=True)

    def test_ppm_index_matches_exhaustive_at_mass_dependent_windows(self):
        peaks = ((100.003, 12.), (1000.006, 15.))
        spectrum = ExperimentalSpectrum('0005a', peaks, {})
        indexed = ExperimentalIndex({'0005a': spectrum})
        reference = ((100., 100.), (1000., 50.), (700., 60.))
        neighbors = indexed.neighbors(reference, .1, 10)['0005a']
        self.assertEqual(neighbors, [[], [1], []])
        self.assertEqual(score_model(reference, peaks, ppm=10),
                         score_model(reference, peaks, ppm=10, neighbor_indices=neighbors))

    def test_sparse_score_is_flagged_and_single_match_stays_unresolved(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            _, _, mgf = invented(root)
            with mgf.open('a') as stream:
                stream.write('BEGIN IONS\nTITLE=sparse-fit\nSMILES=CN\n100 100\n110 96\n900 .01\nEND IONS\n')
            simplified = root / 'updated-fingerprints.csv'
            with ReferenceIndex(mgf, root / 'fixture.sqlite3') as index:
                index.write_simplified(simplified)
            queries = {sid: ExperimentalSpectrum(sid, tuple(peaks), {}) for sid, peaks in (
                ('one', [(100., 100.)]), ('two', [(100., 100.), (110., 96.)]))}
            settings = Settings(minimum_gap=0, extra_candidates=0)
            with Checkpoint(root / 'sparse.sqlite3', {}, resume=False) as checkpoint:
                shortlists = screen_references(iter_simplified(simplified), ExperimentalIndex(queries), settings,
                                               checkpoint, lambda value: value)
            with ReferenceIndex(mgf, root / 'fixture.sqlite3') as index:
                single = refine_spectrum(queries['one'], shortlists['one'], index, settings)
                double = refine_spectrum(queries['two'], shortlists['two'], index, settings)
            self.assertEqual(single['category'], 'Unresolved')
            self.assertTrue(single['limited_experimental_information'])
            self.assertLessEqual(single['best']['final']['score'], 20.)
            self.assertEqual(double['category'], 'Preliminary candidate')
            self.assertTrue(double['limited_experimental_information'])
            self.assertLessEqual(double['best']['final']['score'], 40.)

    def test_metadata_conflicts_and_collision_energy_warning(self):
        record = ReferenceRecord('fixture', 0, 12, 'CC', None, 400., 'negative', '1-', '[M-H]-', '35 ev', 3)
        comparison = compare_metadata({'precursor_mz': '400.05', 'polarity': 'positive', 'charge': '1+',
                                       'adduct': '[M+H]+', 'collision_energy': '10 ev'}, record, Settings())
        self.assertEqual(comparison['conflicts'], ['polarity', 'charge', 'adduct'])
        self.assertEqual(comparison['warnings'], ['collision_energy'])
        self.assertEqual(comparison['fields']['precursor_mz']['status'], 'agrees')

    def test_reference_alternatives_survive_beam_departure(self):
        peaks = ((100., 100.), (200., 60.), (300., 50.))
        indexed = ExperimentalIndex({'0001': ExperimentalSpectrum('0001', peaks, {})})
        rows = [SimplifiedReference(0, 'CO', (peaks[0], (500., 60.), (600., 50.))),
                SimplifiedReference(1, 'CC', (peaks[0], peaks[1], (600., 50.))),
                SimplifiedReference(2, 'CO', peaks)]
        settings = Settings(progression=((3, 1),), extra_candidates=0, reference_alternatives=2)
        with TemporaryDirectory() as folder:
            with Checkpoint(Path(folder) / 'check.sqlite3', {'case': 'alternates'}, resume=False) as cp:
                shortlist = screen_references(rows, indexed, settings, cp, lambda smiles: smiles)
                self.assertEqual([r['row_index'] for r in shortlist['0001']['CO']], [2])
                complete_reference_alternatives(rows, indexed, shortlist, settings, cp, lambda smiles: smiles)
                self.assertEqual([r['row_index'] for r in shortlist['0001']['CO']], [2, 0])
                self.assertIsNone(cp.alternatives_cursor())

    def test_command_all_with_two_workers(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            experimental, simplified, mgf = invented(root)
            output = root / 'all results'
            command = [sys.executable, str(Path(__file__).resolve().parents[1] / 'progressive_spectral_match.py'),
                       '--experimental', str(experimental), '--simplified', str(simplified), '--reference',
                       str(mgf), '--output', str(output), '--all', '--workers', '2']
            subprocess.run(command, capture_output=True, text=True, check=True, timeout=20)
            with (output / 'best_molecular_matches.csv').open(newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([(r['Spectrum ID'], r['SMILES']) for r in rows], [('0001a', 'CO'), ('0002', 'CO')])
