import math
import unittest

from spectral_matching.peak_alignment import candidate_indices
from spectral_matching.similarity import MODELS, full_score, model_alpha, prepare_spectrum, screen_score, score_model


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

    def test_power_transform_handles_alpha_zero_and_proportional_intensities(self):
        for alpha in (0, .25, .5, .75, 1):
            with self.subTest(alpha=alpha):
                source = ((50, 0), (100, 100), (200, 25), (300, 1))
                transformed = prepare_spectrum(source, alpha)
                self.assertEqual(transformed.transformed, (0, 100 ** alpha, 25 ** alpha, 1))
                proportional = tuple((mass, intensity / 4) for mass, intensity in source)
                score = score_model(source, proportional, alpha=alpha)
                self.assertAlmostEqual(score['cosine'], 1)
                self.assertEqual(score['reference_peaks_count'], 4)
                self.assertEqual(score['experimental_coverage'], .75)
                self.assertEqual(score['positive_experimental_peaks'], 3)
                self.assertTrue(score['sparse_experimental'])

    def test_combined_formula_uses_both_full_vectors_and_separate_penalty(self):
        reference = [(100, 100), (200, 25)]
        experimental = [(100, 100), (300, 25)]
        combined = score_model(reference, experimental)
        expected = 100 * (.30 * .8 + .25 * .5 + .25 * .5 + .15 + .05 * (2/3))
        self.assertAlmostEqual(combined['cosine'], .8)
        self.assertAlmostEqual(combined['reference_coverage'], .5)
        self.assertAlmostEqual(combined['experimental_coverage'], .5)
        self.assertAlmostEqual(combined['weighted_coverage'], 2/3)
        self.assertAlmostEqual(combined['unadjusted_score'], expected)
        self.assertAlmostEqual(combined['evidence_adjusted_score'], expected / 5)
        self.assertAlmostEqual(combined['score'], expected / 5)
        self.assertAlmostEqual(score_model(reference, experimental, penalty_peaks=0)['score'], expected)
        self.assertAlmostEqual(score_model(reference, experimental, model='combined')['score'], expected)

    def test_one_dominant_peak_no_longer_looks_like_a_strong_match(self):
        reference = [(500, 1_000_000)] + [(100 + i, 1) for i in range(30)]
        experimental = [(500, 1_000_000)] + [(200 + i, 1) for i in range(30)]
        historical = score_model(reference, experimental, model='legacy_weighted')
        corrected = score_model(reference, experimental)
        self.assertGreater(historical['score'], 99)
        self.assertLess(corrected['score'], 11)
        self.assertEqual(corrected['matched_peaks'], 1)
        self.assertEqual(corrected['evidence_factor'], .2)
        sparse = score_model([(500, 10)], [(500, 1)])
        self.assertAlmostEqual(sparse['unadjusted_score'], 100)
        self.assertAlmostEqual(sparse['score'], 20)
        self.assertTrue(sparse['sparse_experimental'])

    def test_ppm_replaces_absolute_window_and_retains_signed_offsets(self):
        reference = [(100, 10), (1000, 10)]
        experimental = [(100.005, 10), (999.995, 10)]
        by_ppm = score_model(reference, experimental, ppm=10)
        self.assertEqual(by_ppm['matched_peaks'], 1)
        self.assertEqual(by_ppm['pairs'], [[1, 1]])
        self.assertAlmostEqual(by_ppm['mass_alignment'], .5)
        self.assertAlmostEqual(by_ppm['mean_signed_mass_error'], -.005)
        self.assertAlmostEqual(by_ppm['mean_signed_mass_error_ppm'], -5)
        error = by_ppm['mass_errors'][0]
        self.assertAlmostEqual(error['signed_error_mz'], -.005)
        self.assertAlmostEqual(error['absolute_error_mz'], .005)
        self.assertAlmostEqual(error['tolerance_mz'], .01)
        self.assertEqual(score_model(reference, experimental)['matched_peaks'], 2)

    def test_model_index_path_agrees_with_direct_score(self):
        experimental = ((100.001, 17), (102, 5), (199.997, 33), (300.002, 5), (400, 90))
        reference = tuple(self.reference)
        options = candidate_indices(reference, experimental, .1, ppm=50)
        for model in MODELS:
            with self.subTest(model=model):
                alpha = model_alpha(model, .25)
                indexed = score_model(reference, experimental, ppm=50, model=model, alpha=.25,
                                      screening=True, neighbor_indices=options,
                                      prepared_reference=prepare_spectrum(reference, alpha),
                                      prepared_experiment=prepare_spectrum(experimental, alpha))
                raw = score_model(reference, experimental, ppm=50, model=model, alpha=.25, screening=True)
                self.assertEqual(indexed, raw)

    def test_unweighted_ties_prefer_better_mass_error_and_no_reuse(self):
        reference = [(100, 1), (100.088, 1)]
        experimental = [(99.98, 10), (100.002, 100), (100.092, 8)]
        result = score_model(reference, experimental, .1, alpha=0)
        self.assertEqual(result['pairs'], [[0, 1], [1, 2]])
        self.assertEqual(result['matched_peaks'], 2)
        self.assertEqual(len({j for _, j in result['pairs']}), 2)
        self.assertAlmostEqual(result['mean_signed_mass_error'], .003)


if __name__ == "__main__":
    unittest.main()
