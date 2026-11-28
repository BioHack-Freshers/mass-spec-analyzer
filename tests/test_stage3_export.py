import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from biohack.danylo.stage3_export import export_stage3

class Stage3ExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        Path('cache').mkdir(exist_ok=True)

    def test_categorises_only_explicit_accepted_measurements(self):
        with tempfile.TemporaryDirectory(dir='cache') as tmp:
            target = Path(tmp) / 'new'
            record = lambda status, accepted, mz: {'spectrum_id': '0001a', 'mz': mz,
                'relative_intensity': 50.0, 'classification': status, 'accepted': accepted}
            calls = []
            def fake(records, qc, dest):
                calls.append((list(records), list(qc), dest))
                dest.mkdir()
                return {'qc_xlsx': dest/'quality_control.xlsx'}
            with patch('biohack.danylo.stage3_export.export_results', fake):
                result = export_stage3([record('high', True, 42), record('preliminary', True, 45),
                                        record('preliminary', False, 46)],
                                       [{'spectrum_id':'0002','status':'unresolved'}], target)
            self.assertEqual([len(c[0]) for c in calls], [1, 1])
            self.assertTrue(all(c[0][0]['verified'] for c in calls))
            self.assertEqual(result['summary']['high_confidence_rows'], 1)
            self.assertEqual(result['summary']['preliminary_rows'], 1)
            self.assertTrue(result['report'].exists())

    def test_unclassified_accepted_record_rejected(self):
        with tempfile.TemporaryDirectory(dir='cache') as tmp:
            with self.assertRaises(ValueError):
                export_stage3([{'accepted':True}], [], Path(tmp)/'new')

if __name__ == '__main__': unittest.main()
