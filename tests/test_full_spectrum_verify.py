import csv
import json
import tempfile
import unittest
from pathlib import Path
from biohack.full_spectrum_verify import read_selected_reference_spectra, full_cosine, verify


class FullSpectrumTests(unittest.TestCase):
    def test_one_to_one_optimal_and_unmatched_norms(self):
        ref=[(100.,100.),(100.1,1.),(200.,10.)]
        exp=[(100.05,1.),(100.0,100.),(200.,10.)]
        result=full_cosine(ref,exp,.1)
        self.assertAlmostEqual(result['cosine_percent'],100.)
        self.assertEqual(result['matched_peaks'],3)
        result=full_cosine([(100.,1.),(100.01,1.)],[(100.005,1.)],.1)
        self.assertEqual(result['matched_peaks'],1)
        self.assertAlmostEqual(result['cosine_percent'],100/2**.5)

    def test_stream_compression_index_signature_and_metadata(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'library.mgf'
            p.write_text('BEGIN IONS\nSMILES=SKIP\n1 1\nEND IONS\nBEGIN IONS\nSMILES=ABC\nTITLE=test\nPEPMASS=500 25\n100 2\n200 10\n300 5\n400 3\nEND IONS\n')
            expected={0:{'smiles':'ABC','reference_peaks':[[200,100],[300,50],[400,30]]}}
            found,errors=read_selected_reference_spectra(p,expected)
            self.assertEqual(errors,{})
            self.assertEqual(found[0]['metadata']['PEPMASS'],'500 25')
            self.assertEqual(len(found[0]['peaks']),4)
            expected[0]['smiles']='OTHER'
            found,errors=read_selected_reference_spectra(p,expected)
            self.assertFalse(found);self.assertIn(0,errors)

    def test_same_smiles_different_reference_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'lib.mgf'
            path.write_text('BEGIN IONS\nSMILES=CC\n1 1\n2 2\n3 3\nEND IONS\n'
                            'BEGIN IONS\nSMILES=CC\n4 1\n5 2\n6 3\nEND IONS\n')
            selected={1:{'smiles':'CC','reference_peaks':[[6,100],[5,66.6667],[4,33.3333]]}}
            found,errors=read_selected_reference_spectra(path,selected)
            self.assertEqual(errors,{})
            self.assertEqual(found[1]['peaks'][0][0],4)

    def test_complete_verification(self):
        Path('cache').mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir='cache') as temp:
            p=Path(temp);mgf=p/'lib.mgf';mgf.write_text('BEGIN IONS\nSMILES=CC\nPEPMASS=500\n100 100\n200 50\n300 30\nEND IONS\n')
            exp=p/'exp.csv';exp.write_text('Spectrum ID,m/z,Relative intensity\n0001a,100,100\n0001a,200,50\n0001a,300,30\n')
            data={'tolerances':{'0.1':{'0001a':[{'reference_row':0,'reference_peaks':[[100,100],[200,50],[300,30]],'smiles':'CC','similarity_percent':100}]}}}
            screen=p/'screen.json';screen.write_text(json.dumps(data));out=p/'out.csv'
            result=verify(screen,mgf,exp,out)
            self.assertEqual(result['verified'],1)
            with out.open(newline='') as f:row=next(csv.DictReader(f))
            self.assertEqual(row['Spectrum ID'],'0001a')
            self.assertAlmostEqual(float(row['Full cosine (%)']),100.)
            self.assertEqual(row['Experimental precursor m/z'],'')

if __name__=='__main__':unittest.main()
