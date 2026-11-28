import unittest
import numpy as np
from PIL import Image, ImageDraw
from biohack.danylo.binarize import binarize_rgb
from biohack.danylo.recovery_geometry import detect_baseline, baseline_candidates, normalise_reviewed_peaks


class RecoveryGeometryTests(unittest.TestCase):
    def synthetic(self, rotation=0, yaxis=False):
        image = Image.new('RGB', (500, 300), 'white')
        draw = ImageDraw.Draw(image)
        def p(x,y):
            a=np.deg2rad(rotation); return (round(np.cos(a)*x-np.sin(a)*y+10),round(np.sin(a)*x+np.cos(a)*y+2))
        draw.line([p(25,250),p(450,250)],fill='black',width=1)
        if yaxis: draw.line([p(25,250),p(25,30)],fill='black',width=1)
        for x,height in [(100,150),(200,75),(300,30)]:
            draw.line([p(x,250),p(x,250-height)],fill='black',width=1)
        return binarize_rgb(np.asarray(image))

    def test_missing_y_axis_and_intensity(self):
        for yaxis in (False,True):
            mask=self.synthetic(yaxis=yaxis)
            baseline=detect_baseline(mask)
            self.assertAlmostEqual(baseline['angle_degrees'],0,delta=.5)
            peaks=baseline_candidates(mask,baseline)
            self.assertEqual(len(peaks),3)
            out=normalise_reviewed_peaks(peaks,linear_scale_verified=True,verified_candidates=True,untruncated_max=True)
            np.testing.assert_allclose([p['relative_intensity'] for p in out],[100,50,20],atol=1)
            self.assertTrue(all(p['intensity_method']=='reviewed_peak_height_normalisation' for p in out))

    def test_rotation_and_coordinates(self):
        mask=self.synthetic(rotation=3)
        baseline=detect_baseline(mask)
        self.assertAlmostEqual(baseline['angle_degrees'],3,delta=.5)
        peaks=baseline_candidates(mask,baseline,max_gap=3)
        self.assertEqual(len(peaks),3)
        np.testing.assert_allclose([p['height_pixels'] for p in peaks],[150,75,30],atol=3)

    def test_gridline_is_candidate_not_verified_peak(self):
        image = Image.new('RGB', (500, 300), 'white')
        draw = ImageDraw.Draw(image)
        draw.line([(30,260),(470,260)], fill='black')
        draw.line([(30,260),(30,20)], fill='black')
        draw.line([(110,260),(110,120)], fill='black')
        draw.line([(200,260),(200,30)], fill='black')  # vertical gridline
        draw.line([(330,260),(330,200)], fill='black')
        mask = binarize_rgb(np.asarray(image))
        candidates = baseline_candidates(mask, detect_baseline(mask))
        self.assertEqual(len(candidates), 3)
        self.assertTrue(all(p['classification'] == 'candidate' and p['confidence'] is None for p in candidates))
        with self.assertRaises(ValueError):
            normalise_reviewed_peaks(candidates, linear_scale_verified=True,
                                     verified_candidates=False, untruncated_max=True)

    def test_uncertain_intensity_refused(self):
        peaks=[{'height_pixels': 5}]
        with self.assertRaises(ValueError):
            normalise_reviewed_peaks(peaks,linear_scale_verified=False,verified_candidates=True,untruncated_max=True)

    def test_multiple_baselines_are_ambiguous(self):
        mask=np.zeros((200,300),np.uint8)
        mask[70,20:280]=1; mask[160,20:280]=1
        with self.assertRaises(ValueError): detect_baseline(mask)

if __name__ == '__main__': unittest.main()
