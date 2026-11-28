import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from biohack.stage4_export import collect_results, export_stage4


class Stage4ExportTests(unittest.TestCase):
    def test_prioritizes_original_and_replaces_unresolved_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); old = root/'old'; new = root/'new'; old.mkdir(); new.mkdir()
            (old/'one.json').write_text(json.dumps({'image':'0001.png','status':'preliminary',
                'spectrum_id':'0001','peaks':[{'mz':73.02,'relative_intensity':65,'confidence':'preliminary'}]}))
            (old/'two.json').write_text(json.dumps({'image':'0002.png','status':'unresolved'}))
            (new/'two.json').write_text(json.dumps({'image':'0002.png','status':'B','peaks':[{'mz':20,'relative_intensity':100}]}))
            (new/'three.json').write_text(json.dumps({'image':'0003.png','status':'C','reason':'no baseline','hypotheses':[{'score':0.2}]}))
            rows,qc=collect_results(old,new)
            self.assertEqual([(r['spectrum_id'],r['mz']) for r in rows],[('0001',73.02),('0002',20)])
            self.assertEqual(sorted(q['status'] for q in qc),['B','B','C'])
            self.assertEqual(next(q for q in qc if q['image'] == '0003.png')['hypotheses'],[{'score':0.2}])

    def test_missing_manifest_checkpoint_stays_pending(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); old = root/'old'; new = root/'new'; old.mkdir(); new.mkdir()
            manifest = root/'manifest.csv'; manifest.write_text('image\n0003.png\n')
            rows,qc = collect_results(old,new,manifest)
            self.assertEqual(rows,[])
            self.assertEqual(qc[0]['status'],'C')
            self.assertEqual(qc[0]['source'],'pending')

    def test_outputs_classify_and_do_not_overwrite(self):
        Path('cache').mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir='cache') as temp:
            out=Path(temp)/'results'; calls=[]
            def fake(rows,qc,dir):
                calls.extend(rows);dir.mkdir(); paths={}
                for name in ('spectrum_peaks.csv','spectrum_peaks.xlsx','quality_control.xlsx'):
                    p=dir/name;p.write_text('placeholder');paths[name]=p
                return {'csv':paths['spectrum_peaks.csv'], 'xlsx':paths['spectrum_peaks.xlsx']}
            rows=[{'spectrum_id':'0002','mz':90.0,'relative_intensity':12.0,'classification':'B','verified':True},
                  {'spectrum_id':'0001a','mz':70.0,'relative_intensity':100.0,'classification':'A','verified':True}]
            qc=[{'image':'0003.png','spectrum_id':'0003','status':'C','reason':'ambiguous'}]
            with patch('biohack.stage4_export.export_results',fake):
                result=export_stage4(rows,qc,out)
                with (out/'preliminary_spectra.csv').open() as f:
                    self.assertEqual(list(csv.reader(f))[1],['0002','90.0','12.0'])
                self.assertEqual(result['summary']['total_complete_peak_rows'],2)
                self.assertTrue((out/'unresolved_images.csv').is_file())
                with self.assertRaises(FileExistsError): export_stage4(rows,qc,out)


if __name__ == '__main__': unittest.main()
