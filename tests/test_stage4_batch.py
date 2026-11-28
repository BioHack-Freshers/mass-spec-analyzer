import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from PIL import Image
from biohack.stage4_batch import process_image, remaining_images, save_atomic


class BatchTests(unittest.TestCase):
    def test_checkpoint_atomic_and_remaining_union(self):
        with tempfile.TemporaryDirectory() as tmp:
            old=Path.cwd()
            import os
            try:
                os.chdir(tmp)
                a=Path('cache/stage3_original_v2'); b=Path('cache/recovery_batch/images')
                a.mkdir(parents=True); b.mkdir(parents=True)
                save_atomic(a/'1.json',{'image':'0001.png','status':'unresolved'})
                save_atomic(a/'2.json',{'image':'0002.png','status':'preliminary'})
                save_atomic(b/'3.json',{'image':'0003.jpg','status':'failed'})
                self.assertEqual(remaining_images(),['0001.png','0003.jpg'])
            finally: os.chdir(old)

    def test_complete_synthetic_path_no_unwarranted_high(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'0001.png'; Image.new('RGB',(400,300),'white').save(path)
            segments=[{'top_x':x,'top_y':100+i*20.,'bottom_x':x,'bottom_y':250.,
                       'length':150-i*20,'width':1,'continuity':1,'tilt':0,
                       'rgb':[0,0,0],'colour_deviation':0} for i,x in enumerate([80,160,240])]
            hyp={'slope':0.,'intercept':250.,'segment_indices':[0,1,2],'support':3,
                 'span_pixels':160.,'rms_pixels':0.}
            fit={'hypothesis_index':0,'slope_mz_per_pixel':1.,'intercept_mz':0.,'x_min':0.,'x_max':400.,
                 'labels':[{'tick_x':80.,'tick_y':250.,'mz':80.},{'tick_x':160.,'tick_y':250.,'mz':160.}]}
            with patch('biohack.stage4_batch.cached_mask',return_value=np.zeros((300,400),dtype=np.uint8)), \
                 patch('biohack.stage4_batch.detect_endpoint_baselines',return_value=(segments,[hyp])), \
                 patch('biohack.stage4_batch.recover_calibration',return_value=fit), \
                 patch('biohack.stage4_batch._y_scale',return_value={'labels':[1,2,3]}):
                result=process_image(path)
            self.assertEqual(result['status'],'B',result.get('reason'))
            self.assertEqual(len(result['peaks']),3)
            self.assertEqual([p['mz'] for p in result['peaks']],[80.,160.,240.])
            self.assertAlmostEqual(result['peaks'][0]['relative_intensity'],100)
            self.assertNotEqual(result['status'],'A')

    def test_y_scale_missing_never_fabricates_intensity(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'0002.png';Image.new('RGB',(100,100),'white').save(path)
            result=process_image(path)
            self.assertEqual(result['status'],'C')
            self.assertEqual(result['peaks'],[])

if __name__=='__main__':unittest.main()
