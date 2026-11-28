import csv
import json
import os
from pathlib import Path
import tempfile
import unittest

from biohack.prepare_matching import prepare


class PreparationTests(unittest.TestCase):
    def test_id_precision_quality_sort_and_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            old = Path.cwd()
            try:
                os.chdir(tmp)
                p = Path('input.csv')
                p.write_text('Spectrum ID,m/z,Relative intensity\n0001a,102.030001,50\n0001a,73.001,100\n0001a,73.001,100\n0002,10,20\n0002,10,50\n0003,20,-1\n')
                Path('quality.json').write_text(json.dumps({'0001a': {'status':'B','uncertainty':'assumed linear'}}))
                r = prepare(p, Path('cache/prepared'), quality=Path('quality.json'))
                self.assertEqual(r['spectra'],1); self.assertEqual(r['peak_rows'],2)
                with open('cache/prepared/spectra.csv',newline='') as f:
                    rows = list(csv.reader(f))
                self.assertEqual(rows[1],['0001a','73.001','100'])
                self.assertEqual(rows[2],['0001a','102.030001','50'])
                mgf = Path('cache/prepared/spectra.mgf').read_text()
                self.assertIn('TITLE=0001a\n73.001 100',mgf)
                self.assertNotIn('PEPMASS',mgf)
                qc = json.loads(Path('cache/prepared/preparation_qc.json').read_text())
                self.assertEqual(qc['identical_duplicates_removed'],1)
                self.assertEqual(len(qc['rejections']),2)
                self.assertEqual(qc['quality_by_spectrum']['0001a']['status'],'B')
                with self.assertRaises(FileExistsError): prepare(p,Path('cache/prepared'))
            finally:
                os.chdir(old)

    def test_no_empty_or_external_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            old=Path.cwd()
            try:
                os.chdir(tmp); Path('empty.csv').write_text('Spectrum ID,m/z,Relative intensity\n')
                with self.assertRaises(ValueError): prepare(Path('empty.csv'),Path('cache/no_data'))
                with self.assertRaises(ValueError): prepare(Path('empty.csv'),Path('public'))
            finally: os.chdir(old)

if __name__ == '__main__': unittest.main()
