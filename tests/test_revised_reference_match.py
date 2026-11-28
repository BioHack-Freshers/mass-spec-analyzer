import unittest
import tempfile
import csv
from pathlib import Path
from biohack.revised_reference_match import score_spectrum, run_comparison


class RevisedMatchTests(unittest.TestCase):
    def setUp(self):
        self.reference = [(100.0, 100.0), (200.0, 60.0), (300.0, 50.0)]

    def test_identical_and_coverage_limits(self):
        self.assertAlmostEqual(score_spectrum(self.reference, self.reference)['similarity_percent'], 100.0)
        self.assertEqual(score_spectrum(self.reference, [(500., 100.)])['similarity_percent'], 0)
        one = score_spectrum(self.reference, self.reference[:1])
        two = score_spectrum(self.reference, self.reference[:2])
        self.assertLessEqual(one['similarity_percent'], 100/3 + 1e-10)
        self.assertLessEqual(two['similarity_percent'], 200/3 + 1e-10)
        self.assertEqual(one['mass_accuracy'], 1/3)
        self.assertEqual(two['coverage'], 2/3)

    def test_controlled_error(self):
        exact = score_spectrum(self.reference, self.reference, tolerance_da=.1)
        shifted = score_spectrum(self.reference, [(100.05,100.), (200.,60.), (300.,50.)], .1)
        changed = score_spectrum(self.reference, [(100.,1.), (200.,100.), (300.,1.)], .1)
        self.assertAlmostEqual(shifted['mass_accuracy'], (0.5+1+1)/3, places=10)
        self.assertLess(shifted['similarity_percent'], exact['similarity_percent'])
        self.assertLess(changed['intensity_similarity'], exact['intensity_similarity'])
        self.assertAlmostEqual(score_spectrum(self.reference, self.reference, 0)['similarity_percent'], 100.)

    def test_no_peak_reuse(self):
        ref=[(100.,100.),(100.04,90.),(300.,50.)]
        result=score_spectrum(ref,[(100.02,100.),(300.,50.)],.1)
        self.assertEqual(result['matched_peaks'],2)
        self.assertEqual(sum(p['experimental_mz'] == 100.02 for p in result['matches']), 1)

    def test_accidental_single_coincidence_is_limited(self):
        result = score_spectrum(self.reference, [(100.01, 10.), (155., 100.), (270., 50.)], .1)
        self.assertEqual(result['matched_peaks'], 1)
        self.assertLessEqual(result['similarity_percent'], 100/3 + 1e-10)

    def test_end_to_end_synthetic(self):
        Path('cache').mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir='cache') as tmp:
            root = Path(tmp)
            ref = root/'reference.csv'
            ref.write_text('SMILES,mz_1,intensity_1,mz_2,intensity_2,mz_3,intensity_3\nCC,100,100,200,60,300,50\n')
            spectra = root/'spectra.csv'
            spectra.write_text('Spectrum ID,m/z,Relative intensity\n0001a,100,100\n0001a,200,60\n0001a,300,50\n0002,500,100\n')
            result = run_comparison(ref,spectra,root/'results',tolerances=(.1,),selected=('0001a','missing'))
            self.assertEqual(result['tolerances']['0.1']['all_three_count'], 1)
            self.assertEqual(result['tolerances']['0.1']['selected_candidates']['missing']['status'], 'not present in experimental input')
            with (root/'results'/'ranked_tolerance_0.1.csv').open(newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(rows[0]['Spectrum ID'], '0001a')
            self.assertAlmostEqual(float(rows[0]['Similarity (%)']), 100)
            self.assertEqual(rows[1]['Spectrum ID'], '0002')

    def test_negative_controls(self):
        for tolerance in (.05,.1,.25,.5,1.):
            result=score_spectrum(self.reference,[(50.,50.),(150.,100.),(250.,60.)],tolerance)
            self.assertEqual(result['similarity_percent'],0.)
            self.assertEqual(result['matched_peaks'],0)


if __name__ == '__main__': unittest.main()
