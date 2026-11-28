import unittest
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
from PIL import Image
from biohack.stage5_intensity import normalize_segments, MISSING_AXIS_REASONS, process_cached

class Stage5IntensityTests(unittest.TestCase):
    def setUp(self):
        self.segments=[{'top_x':x,'top_y':100-h,'bottom_x':x,'bottom_y':100,'width':1}
                       for x,h in [(20,60),(40,30),(60,15)]]
        self.baseline={'slope':0.,'intercept':100.}
        self.calibration={'slope_mz_per_pixel':1.,'intercept_mz':50.,'x_min':0.,'x_max':100.}
    def test_height_normalization_and_mz(self):
        peaks=normalize_segments(self.segments,self.baseline,self.calibration)
        self.assertEqual([x['mz'] for x in peaks],[70.,90.,110.])
        self.assertEqual([x['relative_intensity'] for x in peaks],[100.,50.,25.])
    def test_border_and_truncated_rejected(self):
        for change in ({'top_y':1}, {'possible_border_or_axis':True}):
            segments=[dict(s) for s in self.segments];segments[0].update(change)
            with self.assertRaises(ValueError): normalize_segments(segments,self.baseline,self.calibration)
    def test_invalid_scale_rejected(self):
        with self.assertRaises(ValueError):
            normalize_segments(self.segments,self.baseline,dict(self.calibration,slope_mz_per_pixel=-1))
    def test_cached_case_uses_assumptions_without_y_axis(self):
        with tempfile.TemporaryDirectory() as d:
            image=Path(d)/'synthetic.png'; Image.new('RGB',(120,120),'white').save(image)
            hyp={'slope':0.,'intercept':100.,'segment_indices':[0,1,2]}
            prev={'reason':'ValueError: no visible left y-axis for checking a linear intensity scale',
                  'source_sha256':'verified','threshold':20.,'failure_stage':'y-axis scale',
                  'hypotheses':[hyp], 'calibration':self.calibration,'segment_count':3}
            mask=np.zeros((120,120),dtype=np.uint8)
            with patch('biohack.stage5_intensity.sha256',return_value='verified'), \
                 patch('biohack.stage5_intensity.cached_mask',return_value=mask), \
                 patch('biohack.stage5_intensity.detect_endpoint_baselines',return_value=(self.segments,[hyp])), \
                 patch('biohack.stage5_intensity.check_scale_evidence',return_value={'result':'no log label detected'}):
                result=process_cached(image,prev)
            self.assertEqual(result['status'],'B')
            self.assertIn('assumed',result['linearity'])
            self.assertEqual([p['relative_intensity'] for p in result['peaks']],[100,50,25])

    def test_fingerprint_mismatch_rejected(self):
        with patch('biohack.stage5_intensity.sha256',return_value='changed'):
            with self.assertRaisesRegex(ValueError,'does not match'):
                process_cached(Path('fake'),{'reason':next(iter(MISSING_AXIS_REASONS)),
                                             'source_sha256':'other','threshold':20.})

    def test_incompatible_scale_not_eligible(self):
        self.assertNotIn('ValueError: numeric y-axis labels do not establish a linear scale',MISSING_AXIS_REASONS)

if __name__=='__main__':unittest.main()
