import csv
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET

from biohack.full_library_export import build_tables, export_matching


def fixture():
    one = {'smiles':'CC', 'similarity_percent':77.0, 'matched_peaks':2,
           'coverage':2/3, 'mass_accuracy':.6, 'intensity_similarity':.5,
           'explained_experimental_intensity':.4, 'mean_absolute_mass_error':.03,
           'reference_row':0,'reference_peaks':[[100,100]],'matches':[]}
    two = {**one, 'smiles':'CO','similarity_percent':60.0,'reference_row':1}
    return {'tolerances':{'0.1':{'0001a':[one,two], '0002':[]}}}


class FullLibraryExportTests(unittest.TestCase):
    def test_unresolved_by_default_and_explicit_selection(self):
        tables = build_tables(fixture())
        self.assertEqual(tables['best'],[['0001a','',None],['0002','',None]])
        self.assertEqual(len(tables['unresolved']),2)
        self.assertEqual(tables['detail'][0], ['0001a','CC',77.,2,60.,50.,.03,1])
        self.assertEqual(build_tables(fixture(),accepted={'0001a':'CC'})['best'][0],['0001a','CC',77.])
        with self.assertRaises(ValueError): build_tables(fixture(),accepted={'0001a':'CN'})

    def test_preserves_zero_prefix_in_real_xlsx(self):
        Path('cache').mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir='cache') as tmp:
            target=Path(tmp)/'results'
            result=export_matching(fixture(),target)
            with result['best_molecular_matches.csv'].open(newline='') as stream:
                self.assertEqual(list(csv.reader(stream))[1], ['0001a','',''])
            with ZipFile(result['detailed_molecular_matches.xlsx']) as book:
                ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
                sheet=ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
                cell=sheet.find(".//s:c[@r='A2']",ns)
                self.assertIn(cell.get('t'), ('str', 'inlineStr'))
                value = cell.find('s:v',ns) if cell.get('t') == 'str' else cell.find('s:is/s:t',ns)
                self.assertEqual(value.text,'0001a')
                self.assertEqual(sheet.find(".//s:c[@r='C2']",ns).get('t','n'),'n')
            with self.assertRaises(FileExistsError): export_matching(fixture(),target)


if __name__=='__main__': unittest.main()
