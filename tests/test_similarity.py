import math
import unittest

from spectral_matching.similarity import full_score, screen_score


class SimilarityTests(unittest.TestCase):
    def setUp(self):
        self.reference = [(100, 100), (200, 40), (300, 25)]

    def test_exact_and_proportional_full_scores(self):
        for target in (self.reference, [(m, i * .125) for m, i in self.reference]):
            result = full_score(self.reference, target)
            self.assertAlmostEqual(result["score"], 100.0)
            self.assertAlmostEqual(result["cosine"], 1.0)
            self.assertEqual(result["matched_peaks"], 3)

    def test_shift_and_intensity_changes_reduce_score(self):
        shifted = [(100.05, 100), (200, 40), (300, 25)]
        altered = [(100, 1), (200, 100), (300, 1)]
        self.assertAlmostEqual(full_score(self.reference, shifted)["score"], 100 * (1 - .2 / 6))
        self.assertLess(full_score(self.reference, altered)["score"], 100)

    def test_zero_overlap_means_zero_for_both_scores(self):
        for score in (screen_score, full_score):
            result = score(self.reference, [(150, 50), (250, 100)])
            self.assertEqual(result["score"], 0)
            self.assertEqual(result["matched_peaks"], 0)
            self.assertIsNone(result["mean_mass_error"])

    def test_full_norms_include_all_unmatched_peaks(self):
        result = full_score(self.reference + [(450, 1000)], self.reference + [(500, 900)])
        total = sum(weight ** 2 for _, weight in self.reference)
        expected = total / math.sqrt((total + 1000 ** 2) * (total + 900 ** 2))
        self.assertAlmostEqual(result["cosine"], expected)
        self.assertAlmostEqual(result["weighted_reference_coverage"], 165 / 1165)
        self.assertAlmostEqual(result["explained_experimental_intensity"], 165 / 1065)
        self.assertAlmostEqual(result["reference_coverage"], .75)
        self.assertAlmostEqual(result["experimental_coverage"], .75)

    def test_screen_checks_all_three_slots_and_tolerance(self):
        result = screen_score(self.reference, [(100, 100), (200.05, 40), (301, 25)])
        self.assertEqual(result["matched_peaks"], 2)
        self.assertAlmostEqual(result["coverage"], 2 / 3)
        self.assertAlmostEqual(result["mass_alignment"], (1 + .5) / 3)
        self.assertLessEqual(result["score"], 200 / 3)
        self.assertAlmostEqual(result["max_mass_error"], .05)
        self.assertAlmostEqual(result["mean_mass_error"], .025)
        self.assertAlmostEqual(screen_score(self.reference, self.reference, 0)["score"], 100)

    def test_short_reference_count_and_weights(self):
        result = screen_score(self.reference[:2], self.reference, weights=(1, 0, 0))
        self.assertEqual(result["reference_peaks_count"], 2)
        self.assertEqual(result["score"], 100.0)
        self.assertEqual(result["experimental_peaks_count"], 3)

    def test_invalid_peaks_tolerance_and_weights_rejected(self):
        for value in [(float("nan"), 5), (100, float("inf")), (100, -1), (0, 5)]:
            with self.subTest(peak=value), self.assertRaises(ValueError):
                full_score(self.reference, [value])
        with self.assertRaises(ValueError):
            screen_score(self.reference, self.reference, weights=(.5, .5, .5))
        with self.assertRaises(ValueError):
            full_score(self.reference, self.reference, tolerance=-1)


if __name__ == "__main__":
    unittest.main()
