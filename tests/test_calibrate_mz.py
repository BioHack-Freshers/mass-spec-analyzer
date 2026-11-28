import unittest
import numpy as np
from biohack.danylo.calibrate_mz import fit_calibration, parse_tsv

class CalibrationTests(unittest.TestCase):
    def test_fit_and_outlier(self):
        labels = [{'x': x, 'mz': y, 'confidence': 90} for x,y in [(10,100),(110,200),(210,300),(310,400),(150,999)]]
        fit = fit_calibration(labels)
        self.assertAlmostEqual(fit['slope_mz_per_pixel'], 1)
        self.assertAlmostEqual(fit['intercept_mz'], 90)
        self.assertEqual(len(fit['labels']), 4)

    def test_insufficient_labels(self):
        with self.assertRaises(ValueError):
            fit_calibration([{'x': 0, 'mz': 10}, {'x': 1, 'mz': 20}])

    def test_parse_locations(self):
        text = 'left\ttop\twidth\theight\tconf\ttext\n10\t4\t20\t8\t95\t100\n'
        labels = parse_tsv(text, (5, 2), np.eye(3))
        self.assertEqual(labels[0]['x'],25)
        self.assertEqual(labels[0]['mz'],100)

if __name__ == '__main__': unittest.main()
