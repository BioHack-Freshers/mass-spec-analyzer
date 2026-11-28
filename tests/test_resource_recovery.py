import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from PIL import Image
from biohack.resource_recovery import resource_one


class ResourceRecoveryTests(unittest.TestCase):
    def test_resource_fallback_retains_correct_coordinates_and_assumptions(self):
        segments = [dict(top_x=x, top_y=y, bottom_x=x, bottom_y=90., length=90-y, width=1,
                         possible_border_or_axis=False) for x,y in [(20.,30.),(50.,50.),(80.,70.)]]
        hyp = dict(slope=0., intercept=90., segment_indices=[0,1,2], score=.8, score_gap=None)
        fit = dict(slope_mz_per_pixel=1., intercept_mz=0., x_min=0., x_max=100.,
                   labels=[dict(tick_x=20.,tick_y=90.,mz=20.)])
        with tempfile.TemporaryDirectory() as folder:
            source=Path(folder)/'0100.png'; Image.new('RGB',(100,120),'white').save(source)
            with patch('biohack.resource_recovery.detect_endpoint_baselines_striped', return_value=(segments,[hyp],{})), \
                 patch('biohack.resource_recovery.rank_baselines', return_value=[hyp]), \
                 patch('biohack.resource_recovery.recover_calibration', return_value=fit), \
                 patch('biohack.resource_recovery.check_scale_evidence', return_value={'result':'no log label detected'}):
                output=resource_one(source)
        self.assertEqual(output['status'],'B')
        self.assertEqual([p['mz'] for p in output['peaks']],[20.,50.,80.])
        self.assertEqual([p['relative_intensity'] for p in output['peaks']],[100., 100*40/60, 100*20/60])
        self.assertIn('assumed',output['linearity'])
        self.assertIn('assumed',output['baseline_assumption'])

    def test_ambiguous_or_missing_baseline_stays_unresolved(self):
        with tempfile.TemporaryDirectory() as folder:
            source=Path(folder)/'0100.png'; Image.new('RGB',(100,120),'white').save(source)
            with patch('biohack.resource_recovery.detect_endpoint_baselines_striped', return_value=([],[],{})):
                output=resource_one(source)
        self.assertEqual(output['status'],'C')
        self.assertEqual(output['peaks'],[])
        self.assertIn('baseline',output['reason'])

if __name__=='__main__': unittest.main()
