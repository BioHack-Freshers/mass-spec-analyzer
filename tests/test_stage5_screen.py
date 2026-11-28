import unittest
from biohack.stage5_screen import explicit_scale_evidence

class ScaleScreenTests(unittest.TestCase):
    def test_log_and_nonzero_markers(self):
        for text in ['LOG scale','logarithmic scale', 'non-zero baseline', 'baseline is nonzero', 'baseline offset = 10.5']:
            with self.subTest(text=text): self.assertIsNotNone(explicit_scale_evidence(text))
    def test_numeric_tick_does_not_imply_nonzero_baseline(self):
        for text in ['100 50 0','baseline = 0','relative abundance']:
            with self.subTest(text=text): self.assertIsNone(explicit_scale_evidence(text))
if __name__=='__main__':unittest.main()
