import csv
import os
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile
from xml.etree import ElementTree as ET

from biohack.danylo.spreadsheet_export import export_results


class SpreadsheetExportTests(unittest.TestCase):
    def test_synthetic_id_numeric_cells_and_filter(self):
        with tempfile.TemporaryDirectory() as folder:
            prior = Path.cwd()
            try:
                os.chdir(folder)
                rows = [
                    {'spectrum_id': '0001a', 'mz': 125.08, 'relative_intensity': 12, 'verified': True},
                    {'spectrum_id': '0001a', 'mz': 73.02, 'relative_intensity': 65, 'verified': True},
                    {'spectrum_id': '0002', 'mz': 1, 'relative_intensity': None, 'verified': False},
                ]
                out = export_results(rows, [{'spectrum_id':'0001a', 'status':'synthetic preview'}], Path('cache/test'))
                with out['csv'].open(newline='') as f:
                    actual = list(csv.reader(f))
                self.assertEqual(actual[0], ['Spectrum ID', 'm/z', 'Relative intensity'])
                self.assertEqual(actual[1], ['0001a', '73.02', '65'])
                self.assertEqual(len(actual), 3)
                with ZipFile(out['xlsx']) as book:
                    root = ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
                    cells = {item.attrib['r']: item.attrib for item in root.iter() if item.tag.endswith('}c')}
                    self.assertEqual(cells['A2']['t'], 'str')
                    self.assertEqual(cells['B2']['t'], 'n')
                    self.assertEqual(cells['C2']['t'], 'n')
                self.assertTrue(out['qc_xlsx'].exists())
                with self.assertRaises(FileExistsError):
                    export_results(rows, [], Path('cache/test'))
            finally:
                os.chdir(prior)

    def test_reject_invented_out_of_range_and_conflicts(self):
        rows = [{'spectrum_id':'0001', 'mz':2, 'relative_intensity':101, 'verified':True}]
        with self.assertRaises(ValueError):
            export_results(rows, [], Path('cache/unused'))
        rows[0]['relative_intensity'] = 10
        rows.append({**rows[0], 'relative_intensity': 20})
        with self.assertRaises(ValueError):
            export_results(rows, [], Path('cache/unused'))

if __name__ == '__main__': unittest.main()
