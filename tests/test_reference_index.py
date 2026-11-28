"""Synthetic-only input and index tests for the standalone matcher."""

import os
import tempfile
import unittest
from pathlib import Path

from spectral_matching.input_loader import SimplifiedReference, iter_simplified, load_experimental
from spectral_matching.reference_index import ReferenceIndex, source_fingerprint


def invented_block(weak_mass: int, *, mass: str = '150.00001') -> bytes:
    return ('BEGIN IONS\r\nTITLE=Repeated invented title\r\nSMILES=CO\r\n'
            'INCHIKEY=SYNTHETIC-EXAMPLE\r\nPEPMASS=291.25 22\r\n'
            'IONMODE=positive\r\nCHARGE=1+\r\nADDUCT=[M+H]+\r\nCOLLISION_ENERGY_1=20 eV\r\n'
            f'100 500\r\n{mass} 200\r\n200 200\r\n{weak_mass} 100\r\nEND IONS\r\n').encode()


class ReferenceIndexTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        self.mgf = self.folder / 'invented.mgf'
        self.index = self.folder / 'local.sqlite3'
        self.first, self.second = invented_block(49), invented_block(51)
        self.mgf.write_bytes(self.first + self.second)
        self.fingerprint = SimplifiedReference(0, 'CO', ((100, 100), (200, 40), (150.00001, 40)))

    def test_duplicate_titles_keep_all_compatible_records_and_offsets(self):
        with ReferenceIndex(self.mgf, self.index, cache_size=1) as index:
            records = index.associate(self.fingerprint)
            self.assertEqual([record.byte_offset for record in records], [0, len(self.first)])
            self.assertEqual(set(record.reference_id for record in records), {'Repeated invented title'})
            self.assertEqual(records[0].block_length, len(self.first))
            self.assertEqual(records[0].peak_count, 4)
            self.assertEqual(records[0].metadata['precursor_mz'], '291.25')
            self.assertEqual(records[0].metadata['collision_energy'], '20 eV')
            self.assertIn((49, 100), index.get_peaks(records[0]))
            self.assertIn((51, 100), index.get_peaks(records[1]))
            self.assertEqual(list(index._cache), [len(self.first)])
            self.assertEqual(index.source_sha256, source_fingerprint(self.mgf))

    def test_explicit_offset_and_id_must_verify_fingerprint(self):
        with ReferenceIndex(self.mgf, self.index) as index:
            lookup = SimplifiedReference(0, 'CO', self.fingerprint.peaks, 'Repeated invented title', 0)
            self.assertEqual([record.byte_offset for record in index.associate(lookup)], [0])
            wrong_title = SimplifiedReference(0, 'CO', self.fingerprint.peaks, 'Missing', 0)
            self.assertEqual(index.associate(wrong_title), ())
            wrong_mass = SimplifiedReference(0, 'CO', ((100, 100), (200, 40), (151, 40)), byte_offset=0)
            self.assertEqual(index.associate(wrong_mass), ())
            wrong_intensity = SimplifiedReference(0, 'CO', ((100, 100), (200, 39), (150.00001, 40)), byte_offset=0)
            self.assertEqual(index.associate(wrong_intensity), ())

    def test_rounded_fingerprints_require_explicit_precision(self):
        rounded = SimplifiedReference(0, 'CO', ((100, 100), (200, 40), (150, 40)))
        with ReferenceIndex(self.mgf, self.index) as index:
            self.assertEqual(index.associate(rounded), ())
            self.assertEqual(len(index.associate(rounded, mass_decimals=4)), 2)

    def test_reuses_index_and_rebuilds_when_source_changes(self):
        with ReferenceIndex(self.mgf, self.index) as index:
            self.assertFalse(index.reused)
        with ReferenceIndex(self.mgf, self.index) as index:
            self.assertTrue(index.reused)
            record = index.associate(self.fingerprint)[0]
            original = self.mgf.stat()
            self.mgf.write_bytes(invented_block(53) + self.second)
            os.utime(self.mgf, ns=(original.st_atime_ns, original.st_mtime_ns))
            with self.assertRaisesRegex(ValueError, 'changed'):
                index.get_peaks(record)
        with ReferenceIndex(self.mgf, self.index) as index:
            self.assertFalse(index.reused)
            self.assertIn((53, 100), index.get_peaks(index.associate(self.fingerprint)[0]))

    def test_simplified_export_is_verified_and_preserves_existing_files(self):
        output = self.folder / 'simplified.csv'
        with ReferenceIndex(self.mgf, self.index) as index:
            self.assertEqual(index.write_simplified(output), 2)
            rows = list(iter_simplified(output))
            self.assertEqual([row.byte_offset for row in rows], [0, len(self.first)])
            self.assertEqual(rows[0].peaks, self.fingerprint.peaks)
            self.assertEqual([len(index.associate(row)) for row in rows], [1, 1])
            with self.assertRaises(FileExistsError):
                index.write_simplified(output)

    def test_refuses_unrecognized_index_file(self):
        self.index.write_text('keep this file')
        with self.assertRaisesRegex(ValueError, 'already occupied'):
            ReferenceIndex(self.mgf, self.index)
        self.assertEqual(self.index.read_text(), 'keep this file')


class InputLoaderTests(unittest.TestCase):
    def test_csv_keeps_leading_zeros_separate_panels_and_metadata(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / 'invented.csv'
            path.write_text('Spectrum ID,m/z,Relative intensity,Precursor m/z\n'
                            '0001,100,80,322.2\n0001a,102,100,350\n0001,111,30,322.20\n')
            spectra = load_experimental(path)
            self.assertEqual(list(spectra), ['0001', '0001a'])
            self.assertEqual(spectra['0001'].peaks, ((100, 80), (111, 30)))
            self.assertEqual(spectra['0001'].metadata, {'precursor_mz': '322.2'})

    def test_xlsx_preserves_text_and_explicit_zero_padding(self):
        try:
            from openpyxl import Workbook
        except ImportError:
            self.skipTest('openpyxl is unavailable')
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / 'invented.xlsx'
            book = Workbook()
            sheet = book.active
            sheet.append(['Spectrum ID', 'm/z', 'Relative intensity'])
            sheet.append(['0001a', 100, 100])
            sheet.append([2, 120, 80])
            sheet['A3'].number_format = '0000'
            book.save(path)
            self.assertEqual(list(load_experimental(path)), ['0001a', '0002'])
            sheet['A3'].number_format = 'General'
            book.save(path)
            with self.assertRaisesRegex(ValueError, 'Spectrum ID must be text'):
                load_experimental(path)

    def test_bad_peaks_and_duplicate_rows_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / 'invented.csv'
            for rows in ('0001,1,NaN\n', '0001,-1,1\n', '0001,1,1\n0001,1,2\n'):
                with self.subTest(rows=rows):
                    path.write_text('Spectrum ID,m/z,Relative intensity\n' + rows)
                    with self.assertRaises(ValueError):
                        load_experimental(path)


if __name__ == '__main__':
    unittest.main()
