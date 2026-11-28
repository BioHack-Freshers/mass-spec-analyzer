"""Synthetic checks for typed identifiers and evidence retention in reports."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from openpyxl import load_workbook

from spectral_matching.reporting import BEST_COLUMNS, export_reports


def synthetic_results():
    best = {
        'smiles': 'CCC', 'reference_id': 'invented-A', 'rank': 1,
        'stage_scores': {'3': 91.0, '5': 94.0, '20': 95.0},
        'final': {'score': 92.0, 'cosine': 0.9, 'matched_peaks': 2,
                  'reference_coverage': 1, 'experimental_coverage': 2 / 3,
                  'pairs': [(0, 0), (1, 2)]},
        'reference_peaks': [(80.0, 8.0), (110.0, 15.0)],
        'metadata': {'precursor_mz': {'status': 'unavailable'}},
        'alternatives': [{'reference_id': 'invented-C'}],
    }
    eliminated = {'smiles': 'CNC', 'reference_id': 'invented-B',
                  'stage_scores': {'3': 87.0}, 'eliminated_stage': '5'}
    return [
        {'spectrum_id': '0001a', 'category': 'Preliminary candidate',
         'experimental_peaks': [(80.0, 8.0), (101.0, 12.0), (110.0, 15.0)],
         'best': best, 'candidates': [best, eliminated], 'score_gap': None,
         'history': [{'stage': '3', 'retained': ['CCC', 'CNC'], 'extras': ['CNC'],
                      'scores': [{'smiles': 'CCC', 'score': 91.0, 'score_gap': 4.0}]},
                     {'stage': '5', 'retained': ['CCC'], 'eliminated': ['CNC']}]},
        {'spectrum_id': '0002', 'category': 'Ambiguous', 'best': best},
        {'spectrum_id': '0003', 'category': 'Unresolved'},
    ]


class ProgressiveReportingTests(unittest.TestCase):
    def test_main_table_and_diagnostics(self):
        with TemporaryDirectory() as temporary:
            paths = export_reports(iter(synthetic_results()), Path(temporary), html_report=True)
            with paths['best_molecular_matches.csv'].open(newline='') as stream:
                rows = list(csv.reader(stream))
            self.assertEqual(rows, [list(BEST_COLUMNS), ['0001a', 'CCC', '92.0'],
                                    ['0002', '', ''], ['0003', '', '']])
            book = load_workbook(paths['best_molecular_matches.xlsx'])
            self.assertEqual(book.active['A3'].value, '0002')
            self.assertEqual(book.active['A3'].data_type, 's')
            self.assertEqual(book.active['C2'].value, 92)
            self.assertEqual(book.active['C2'].data_type, 'n')
            self.assertEqual(book.active.auto_filter.ref, 'A1:C4')
            book.close()

            with paths['candidate_rankings.csv'].open(newline='') as stream:
                candidate, eliminated = list(csv.DictReader(stream))
            self.assertEqual(eliminated['Five-peak similarity (%)'], '')
            self.assertEqual(eliminated['Elimination stage'], '5')
            self.assertIn('invented-C', candidate['Alternative reference records'])
            with paths['progressive_matching_history.csv'].open(newline='') as stream:
                history = list(csv.DictReader(stream))
            self.assertEqual(history[0]['Retained count'], '2')
            self.assertEqual(history[1]['Eliminated candidates'], '["CNC"]')
            self.assertIn('0001a', paths['diagnostics'].read_text())
            pages = ''.join(p.read_text() for p in paths['diagnostics'].parent.glob('*.html'))
            self.assertIn('Matched and unmatched fragment peaks', pages)
            self.assertIn('Experimental stick spectrum', pages)

    def test_report_replacement_and_literal_spreadsheet_text(self):
        with TemporaryDirectory() as temporary:
            directory = Path(temporary)
            results = synthetic_results()[:1]
            results[0]['best']['smiles'] = '=1+1'
            out = export_reports(results, directory)
            export_reports(results, directory)
            self.assertNotIn('diagnostics', out)
            book = load_workbook(out['best_molecular_matches.xlsx'])
            self.assertEqual(book.active['B2'].data_type, 's')
            self.assertEqual(book.active['B2'].value, '=1+1')
            book.close()
            with out['best_molecular_matches.csv'].open(newline='') as stream:
                self.assertEqual(list(csv.reader(stream))[1][1], "'=1+1")

    def test_retains_unresolved_rank_one_and_reports_aligned_errors(self):
        result = synthetic_results()[0]
        result.update(category='Unresolved', reason='Only one peak matched',
                      scoring={'alpha': .5, 'tolerance_ppm': 40})
        best = result['best']
        best['stage_evidence'] = {'5': {'experimental_coverage': .3}}
        best['final'].update(score=16.6, unadjusted_score=83.0, evidence_adjusted_score=16.6,
                             evidence_factor=.2, matched_peaks=1, pairs=[(0, 0)], alpha=.5,
                             model='combined_evidence', tolerance_ppm=40, sparse_experimental=True,
                             mean_signed_mass_error=-.002, mean_signed_mass_error_ppm=-25,
                             mass_errors=[{'reference_index': 0, 'experimental_index': 0,
                                           'reference_mz': 80.0, 'experimental_mz': 79.998,
                                           'signed_error_mz': -.002, 'absolute_error_mz': .002,
                                           'signed_error_ppm': -25, 'tolerance_mz': .0032}])
        result['experimental_peaks'][0] = (79.998, 8.0)
        with TemporaryDirectory() as temporary:
            paths = export_reports([result], Path(temporary), html_report=True)
            with paths['best_molecular_matches.csv'].open(newline='') as stream:
                self.assertEqual(list(csv.reader(stream))[1], ['0001a', '', ''])
            with paths['top_ranked_predictions.csv'].open(newline='') as stream:
                prediction, = csv.DictReader(stream)
            self.assertEqual(prediction['Spectrum ID'], '0001a')
            self.assertEqual(prediction['Candidate SMILES'], 'CCC')
            self.assertEqual(prediction['Confidence category'], 'Unresolved')
            self.assertEqual(prediction['Decision reason'], 'Only one peak matched')
            self.assertEqual(float(prediction['Unadjusted score (%)']), 83.0)
            self.assertEqual(float(prediction['Evidence-adjusted score (%)']), 16.6)
            with paths['candidate_rankings.csv'].open(newline='') as stream:
                candidate, _ = csv.DictReader(stream)
            self.assertEqual(json.loads(candidate['Stage score components']), best['stage_evidence'])
            self.assertEqual(float(candidate['Mean signed mass error (ppm)']), -25)
            with paths['peak_match_errors.csv'].open(newline='') as stream:
                match, = csv.DictReader(stream)
            self.assertEqual(float(match['Signed error (m/z)']), -.002)
            self.assertEqual(float(match['Absolute error (m/z)']), .002)
            self.assertEqual(float(match['Mass tolerance (m/z)']), .0032)
            pages = ''.join(p.read_text() for p in paths['diagnostics'].parent.glob('*.html'))
            self.assertIn('Evidence-adjusted score (%)', pages)


if __name__ == '__main__':
    unittest.main()
