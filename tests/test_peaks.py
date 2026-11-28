import unittest
import numpy as np
from biohack.danylo.peaks import find_peaks


class PeakTests(unittest.TestCase):
    def test_sticks_axis_and_gap(self):
        mask = np.zeros((30, 50), dtype=np.uint8)
        mask[25, 3:47] = 1  # horizontal axis
        mask[2:26, 3] = 1  # vertical axis
        mask[10:25, 12] = 1
        mask[5:25, 25:27] = 1
        mask[17, 25:27] = 0
        mask[22:25, 40] = 1  # too short
        peaks = find_peaks(mask, 3, 2, 46, 25, min_height=5, max_gap=1)
        self.assertEqual([(p['x_pixel'], p['height_pixels']) for p in peaks], [(12, 15), (25, 20)])
        self.assertEqual((peaks[1]['left_x_pixel'], peaks[1]['right_x_pixel']), (25, 26))

    def test_invalid_bounds(self):
        with self.assertRaises(ValueError):
            find_peaks(np.zeros((10, 10), dtype=np.uint8), 0, 0, 10, 9)


if __name__ == '__main__': unittest.main()
