import os
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from biohack.match_spreadsheet import export_ranked_workbook


class MatchSpreadsheetTests(unittest.TestCase):
    def test_preserves_identifier_and_numeric_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            old = Path.cwd()
            try:
                os.chdir(tmp)
                row = {'Spectrum ID':'0102a', 'SMILES':'CC', 'Similarity (%)':33.25,
                       'Matched peaks':1, 'Mass accuracy':0.25, 'Intensity similarity':0.75, 'Rank':1}
                row2 = {**row, 'Spectrum ID':'0555', 'Rank':2}
                output = export_ranked_workbook([row, row2], Path('cache/rank.xlsx'))
                with ZipFile(output) as z:
                    xml = z.read('xl/worksheets/sheet1.xml')
                    shared = z.read('xl/sharedStrings.xml') if 'xl/sharedStrings.xml' in z.namelist() else b''
                    self.assertIn(b'0102a', xml + shared)
                    ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
                    root=ET.fromstring(xml)
                    cells={c.attrib['r']:c for c in root.findall('.//x:c',ns)}
                    self.assertNotEqual(cells['A2'].attrib.get('t'), 'n')
                    self.assertEqual(cells['A3'].attrib.get('t'), 'str')
                    self.assertEqual(cells['A3'].find('x:v', ns).text, '0555')
                    self.assertIn(cells['C2'].attrib.get('t', 'n'), ('n',))
                with self.assertRaises(FileExistsError): export_ranked_workbook([row],output)
            finally:
                os.chdir(old)

    def test_invalid_scores_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            old=Path.cwd()
            try:
                os.chdir(tmp)
                with self.assertRaises(ValueError):
                    export_ranked_workbook([{'Spectrum ID':'0001','SMILES':'C','Similarity (%)':101,
                      'Matched peaks':1,'Mass accuracy':1,'Intensity similarity':1,'Rank':1}],Path('cache/bad.xlsx'))
            finally: os.chdir(old)

if __name__ == '__main__': unittest.main()
