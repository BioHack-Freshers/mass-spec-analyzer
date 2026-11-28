import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from biohack.danylo.binarize import binarize_rgb, load_mask, process_image
from biohack.danylo.inspect_image import inspect_image
import os


class BinarizationTests(unittest.TestCase):
    def test_thresholds_and_coordinate_preservation(self):
        # Includes an exact Euclidean boundary: (243, 239, 255) is distance 20.
        rgb = np.array([[[255, 255, 255], [254, 255, 255], [245, 255, 255]],
                        [[243, 239, 255], [225, 255, 255], [205, 255, 255]]], dtype=np.uint8)
        expected = {
            0: [[0, 1, 1], [1, 1, 1]],
            10: [[0, 0, 0], [1, 1, 1]],
            20: [[0, 0, 0], [0, 1, 1]],
            30: [[0, 0, 0], [0, 0, 1]],
            50: [[0, 0, 0], [0, 0, 0]],
        }
        for threshold, values in expected.items():
            with self.subTest(threshold=threshold):
                np.testing.assert_array_equal(binarize_rgb(rgb, threshold), values)

    def test_png_and_jpeg_cache_round_trip(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            rgb = np.full((7, 9, 3), 255, dtype=np.uint8)
            rgb[2:5, 3:6] = 0
            for ext in ('png', 'jpg'):
                path = root / f'image.{ext}'
                Image.fromarray(rgb).save(path)
                original = path.read_bytes()
                cache = root / f'{ext}.npz'
                stats = process_image(path, cache, 20)
                mask, threshold = load_mask(cache)
                with Image.open(path) as image:
                    expected = binarize_rgb(np.asarray(image.convert('RGB')), 20)
                np.testing.assert_array_equal(mask, expected)
                self.assertEqual(mask.shape, (7, 9))
                self.assertEqual(threshold, 20)
                self.assertEqual(stats['foreground_percent'], 100 * np.count_nonzero(mask) / mask.size)
                self.assertEqual(path.read_bytes(), original)
                self.assertEqual(cache.stat().st_mode & 0o777, 0o600)

    def test_inspection_outputs_match(self):
        with tempfile.TemporaryDirectory() as folder:
            previous = Path.cwd()
            try:
                os.chdir(folder)
                image = Path('example.png')
                rgb = np.array([[[255, 255, 255], [0, 0, 0]],
                                [[245, 255, 255], [200, 255, 255]]], dtype=np.uint8)
                Image.fromarray(rgb).save(image)
                original = image.read_bytes()
                result = inspect_image(image, 20)
                mask, threshold = load_mask(result['packed'])
                np.testing.assert_array_equal(mask, [[0, 1], [0, 1]])
                self.assertEqual(threshold, 20)
                with Image.open(result['preview']) as preview:
                    np.testing.assert_array_equal(np.asarray(preview), [[255, 0], [255, 0]])
                self.assertEqual(result['geometry']['status'], 'not_estimated')
                self.assertTrue(result['geometry_file'].is_file())
                self.assertEqual(image.read_bytes(), original)
            finally:
                os.chdir(previous)

    def test_invalid_threshold(self):
        for threshold in (-1, float('nan'), float('inf')):
            with self.assertRaises(ValueError):
                binarize_rgb(np.zeros((1, 1, 3), dtype=np.uint8), threshold)


if __name__ == '__main__':
    unittest.main()
