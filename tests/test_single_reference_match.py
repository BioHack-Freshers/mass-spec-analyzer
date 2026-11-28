import csv
import tempfile
import unittest
from pathlib import Path
from biohack.single_reference_match import match_spectrum, read_reference, run


class SingleReferenceMatcherTests(unittest.TestCase):
    def test_full_vector_cosine_and_zero(self):
        ref = [(100., 100.), (200., 50.), (300., 25.)]
        result = match_spectrum(ref, [(100.02,100.),(200.,50.),(300.,25.)], .1)
        self.assertAlmostEqual(result['similarity_percent'], 100)
        self.assertEqual(result['matched_peaks'], 3)
        self.assertEqual(match_spectrum(ref, [(999.,10.)], .1)['similarity_percent'], 0)
        self.assertLess(match_spectrum(ref, [(100.,100.),(200.,50.),(300.,25.),(400.,100.)], .1)['similarity_percent'], 100)

    def test_one_to_one_matching_optimises_global_score(self):
        ref = [(100., 10.), (100.08, 20.)]
        exp = [(100.04, 20.), (100.0, 10.)]
        result = match_spectrum(ref, exp, .05)
        self.assertEqual(result['matched_peaks'], 2)
        self.assertAlmostEqual(result['similarity_percent'], 100)
        self.assertEqual(match_spectrum(ref, [(100.04,20.)], .05)['matched_peaks'], 1)

    def test_pipeline_and_overwrite_guard(self):
        with tempfile.TemporaryDirectory(dir='cache') as tmp:
            root = Path(tmp)
            reference = root/'reference.csv'; reference.write_text('SMILES,mz_1,intensity_1,mz_2,intensity_2,mz_3,intensity_3\nCC,100,100,200,50,300,25\n')
            experiment = root/'spectra.csv'; experiment.write_text('Spectrum ID,m/z,Relative intensity\n0001,100,100\n0001,200,50\n0001,300,25\n0002,777,12\n')
            folder = root/'images'; folder.mkdir(); (folder/'0001.png').write_bytes(b'')
            output = root/'ranked.csv'
            result = run(reference, experiment, output, image_folder=folder)
            self.assertEqual(result['best']['spectrum_id'], '0001')
            with output.open(newline='') as f: rows = list(csv.DictReader(f))
            self.assertEqual(rows[0]['image'], '0001.png')
            self.assertEqual(rows[0]['reference_smiles'], 'CC')
            self.assertEqual(rows[1]['reference_smiles'], 'CC')
            self.assertEqual(rows[1]['matched_peaks'], '0')
            with self.assertRaises(FileExistsError): run(reference, experiment, output, image_folder=folder)

    def test_no_reference_row(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref=Path(tmp)/'x.csv';ref.write_text('SMILES,mz_1,intensity_1,mz_2,intensity_2,mz_3,intensity_3\n')
            with self.assertRaises(ValueError): read_reference(ref, 0)


if __name__ == '__main__': unittest.main()
