import random
import unittest

from spectral_matching.peak_alignment import align_peaks, candidate_indices


def exhaustive_dot(reference, experiment, tolerance):
    """Independent small-spectrum optimum, used as a synthetic oracle."""
    def visit(index, used):
        if index == len(reference):
            return 0
        mass, intensity = reference[index]
        best = visit(index + 1, used)
        for other, (target, weight) in enumerate(experiment):
            if other not in used and abs(mass - target) <= tolerance:
                best = max(best, intensity * weight + visit(index + 1, used | {other}))
        return best
    return visit(0, set())


class PeakAlignmentTests(unittest.TestCase):
    def test_no_peak_reuse(self):
        pairs = align_peaks([(100, 1), (100.04, 2)], [(100.02, 3)], .1)
        self.assertEqual(pairs, [(1, 0)])

    def test_can_reroute_earlier_assignment(self):
        reference = [(100, 8), (100.15, 5)]
        experiment = [(100.05, 10), (99.95, 7)]
        self.assertEqual(align_peaks(reference, experiment, .11), [(0, 1), (1, 0)])

    def test_prefers_smaller_matching_when_weight_is_higher(self):
        reference = [(100, 100), (100.15, 1)]
        experiment = [(100.05, 100), (99.95, 1)]
        self.assertEqual(align_peaks(reference, experiment, .11), [(0, 0)])

    def test_sparse_assignment_agrees_with_exhaustive_weight(self):
        rng = random.Random(517)
        for _ in range(60):
            ref = [(100 + rng.choice(range(7)) / 10, rng.randint(1, 20)) for _ in range(4)]
            exp = [(100 + rng.choice(range(7)) / 10, rng.randint(1, 20)) for _ in range(5)]
            tolerance = rng.choice((0.0, .1, .25, .6))
            pairs = align_peaks(ref, exp, tolerance)
            self.assertEqual(len(pairs), len({i for i, _ in pairs}))
            self.assertEqual(len(pairs), len({j for _, j in pairs}))
            self.assertTrue(all(abs(ref[i][0] - exp[j][0]) <= tolerance for i, j in pairs))
            self.assertEqual(sum(ref[i][1] * exp[j][1] for i, j in pairs),
                             exhaustive_dot(ref, exp, tolerance))

    def test_bisect_agrees_with_absolute_error_guard(self):
        reference = [(100.0, 4), (1.0, 5), (50.0, 2)]
        experiment = [(100.1, 1), (100.099, 4), (0.9, 1), (1.1, 1), (50.0, 0)]
        tolerance = 0.1
        expected = [[j for j, (mass, intensity) in enumerate(experiment)
                     if intensity > 0 and abs(mass - ref) <= tolerance] for ref, _ in reference]
        self.assertEqual(candidate_indices(reference, experiment, tolerance), expected)

    def test_bisect_survives_cancellation_in_large_tolerance(self):
        self.assertEqual(candidate_indices([(1e16, 1)], [(1.5, 1)], 9999999999999998.0), [[0]])


if __name__ == "__main__":
    unittest.main()
