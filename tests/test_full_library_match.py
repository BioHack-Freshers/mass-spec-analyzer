import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from biohack.full_library_match import MassIndex, benchmark, run_screen
from biohack.revised_reference_match import score_spectrum


class IndexedMatchingTests(unittest.TestCase):
    def test_index_matches_exhaustive_and_no_peak_reuse(self):
        spectra = {'0001': [(100.04, 20.), (200., 50.), (999., 100.)],
                   '0002a': [(700., 10.), (800., 20.)]}
        ref = [(100., 100.), (100.08, 90.), (200., 50.)]
        idx = MassIndex(spectra)
        candidates = idx.candidates(ref, .1)
        self.assertEqual(set(candidates), {'0001'})
        expected = score_spectrum(ref, spectra['0001'], .1)
        actual = score_spectrum(ref, candidates['0001'], .1)
        self.assertEqual(actual['matched_peaks'], 2)
        self.assertAlmostEqual(actual['similarity_percent'], expected['similarity_percent'])

    def test_benchmark_checkpoint_and_top10_distinct(self):
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            reference = root/'ref.csv'; spectra = root/'spectra.csv'; output = root/'private'
            with reference.open('w',newline='') as f:
                w=csv.writer(f);w.writerow(['SMILES','mz_1','intensity_1','mz_2','intensity_2','mz_3','intensity_3'])
                for i in range(1000): w.writerow([f'C{i%12}',100,100,200,60,300,50])
            spectra.write_text('Spectrum ID,m/z,Relative intensity\n0001,100,100\n0001,200,60\n0001,300,50\n0002a,500,100\n')
            with patch('biohack.full_library_match._structure_key_factory',return_value=(lambda x:x,'exact')):
                b=benchmark(reference,spectra,output,count=1000)
                self.assertTrue(b['passed'])
                data=run_screen(reference,spectra,output,checkpoint_interval=500)
                self.assertEqual(data['reference_rows'],1000)
                self.assertEqual(data['unique_reference_molecules'],12)
                contents=json.loads((output/'screening.json').read_text())
                result=contents['tolerances']['0.1']
                self.assertEqual(len(result['0001']),10)
                self.assertEqual(len({x['smiles'] for x in result['0001']}),10)
                self.assertEqual(result['0002a'],[])
                self.assertEqual(result['0001'][0]['reference_row'],0)
                self.assertAlmostEqual(result['0001'][0]['similarity_percent'],100)
                result_again=run_screen(reference,spectra,output,checkpoint_interval=500)
                self.assertEqual(result_again['reference_rows'],1000)

    def test_reject_unbenchmarked_run(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(ValueError):
                run_screen(Path(folder)/'x',Path(folder)/'y',Path(folder))

if __name__=='__main__':unittest.main()
