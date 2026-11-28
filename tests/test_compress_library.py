import csv
import tempfile
import unittest
from pathlib import Path
from biohack.compress_library import compress_library


class CompressLibraryTests(unittest.TestCase):
    def test_top_three_and_invalid_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / 'synthetic.mgf'
            source.write_text('BEGIN IONS\nSMILES=CC\n10 10\n20 40\n30 20\n40 30\n50 nan\nEND IONS\n'
                              'BEGIN IONS\nSMILES=CO\n1 1\n2 2\nEND IONS\n'
                              'BEGIN IONS\n1 1\n2 2\n3 3\nEND IONS\n')
            out = root / 'private' / 'test.csv'
            result = compress_library(source, out)
            with out.open(newline='') as f:
                rows = list(csv.reader(f))
            self.assertEqual(rows[1], ['CC', '20.0', '100.0', '40.0', '75.0', '30.0', '50.0'])
            self.assertEqual((result['processed'], result['saved'], result['skipped']), (3, 1, 2))

    def test_prevents_overwriting_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'source.mgf'
            source.write_text('original')
            with self.assertRaises(ValueError):
                compress_library(source, source)
            self.assertEqual(source.read_text(), 'original')


if __name__ == '__main__':
    unittest.main()
