import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from PIL import Image
from biohack.danylo.batch_recovery import _axis_parameters, _save_atomic, read_manifest, recover_one


class BatchRecoveryTests(unittest.TestCase):
    def test_manifest_and_atomic_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'manifest.csv'
            p.write_text('image\n0001.png\n0002.jpg\n')
            self.assertEqual(read_manifest(p), ['0001.png', '0002.jpg'])
            p.write_text('image\n../bad.png\n')
            with self.assertRaises(ValueError): read_manifest(p)
            out = Path(tmp) / 'record.json'
            _save_atomic(out, {'status': 'failed', 'reason': 'test'})
            self.assertEqual(json.loads(out.read_text())['reason'], 'test')

    def test_coordinates_and_unverified_intensity(self):
        base = {'cos': 1., 'sin': 0., 'baseline_y': 50., 'left': 10, 'right': 90}
        box, y, left, right, slope, matrix = _axis_parameters(base, (100, 100))
        self.assertEqual((left, right, y, slope), (10, 90, 50., 0.))
        np.testing.assert_array_equal(matrix, np.eye(3))
        self.assertEqual(box, (0, 42, 100, 85))
        with tempfile.TemporaryDirectory() as tmp:
            image = Path(tmp) / '0001.png'
            Image.new('RGB', (100, 100), 'white').save(image)
            peak = {'corrected_x': 50., 'height_pixels': 20.}
            fit = {'x_min': 10., 'x_max': 90., 'slope_mz_per_pixel': 2., 'intercept_mz': 100.}
            with patch('biohack.danylo.batch_recovery.cached_mask', return_value=None), \
                 patch('biohack.danylo.batch_recovery.detect_baseline', return_value=base), \
                 patch('biohack.danylo.batch_recovery.baseline_candidates', return_value=[peak]), \
                 patch('biohack.danylo.batch_recovery.recover_calibration', return_value=fit):
                result = recover_one(image)
            self.assertEqual(result['status'], 'needs_review')
            self.assertEqual(result['preliminary_candidates'][0]['preliminary_mz'], 200.)
            self.assertIsNone(result['preliminary_candidates'][0]['relative_intensity'])
            self.assertEqual(result['accepted_peaks'], [])

    def test_failure_is_recorded(self):
        record = recover_one(Path('/missing/example.png'))
        self.assertEqual(record['status'], 'failed')
        self.assertEqual(record['failure_stage'], 'source')
        self.assertIn('FileNotFoundError', record['reason'])

if __name__ == '__main__': unittest.main()
