import unittest
import numpy as np
from PIL import Image, ImageDraw
from biohack.danylo.binarize import binarize_rgb
from biohack.danylo.original_stage3 import reconstruct_candidates, intensity_rows

class Stage3OriginalTests(unittest.TestCase):
 def make(self, grid=False):
  im=Image.new('RGB',(500,300),'white'); d=ImageDraw.Draw(im)
  d.line([(25,25),(25,250),(450,250)],fill='black')
  for x,h in [(100,150),(200,75),(300,30)]: d.line([(x,250),(x,250-h)],fill='black')
  if grid:d.line([(350,25),(350,260)],fill='black')
  return binarize_rgb(np.asarray(im))
 def test_known_geometry_and_mz(self):
  mask=self.make();geometry={'status':'estimated','matrix':np.eye(3)}
  peaks=reconstruct_candidates(mask,geometry)
  self.assertEqual(len(peaks),3)
  old={'candidate_coordinates':[{'corrected_x':p['corrected_x']} for p in peaks], 'calibration':{'slope_mz_per_pixel':1.,'intercept_mz':0.,'x_min':0,'x_max':500,'labels':[1,2,3]}}
  rows,meta=intensity_rows(mask,geometry,old,[p['corrected_x'] for p in peaks]);np.testing.assert_allclose([r['relative_intensity'] for r in rows],[100,50,20],atol=2)
 def test_reject_gridline(self):
  with self.assertRaises(ValueError):reconstruct_candidates(self.make(grid=True),{'status':'estimated','matrix':np.eye(3)})
 def test_stacked_panels_rejected(self):
  mask=self.make();mask[150,25:450]=1
  with self.assertRaises(ValueError):reconstruct_candidates(mask,{'status':'estimated','matrix':np.eye(3)})
 def test_tallest_peak_is_not_taken_as_axis(self):
  mask=np.zeros((300,500),dtype=np.uint8);mask[250,25:451]=1;mask[30:250,200]=1;mask[170:250,300]=1
  with self.assertRaisesRegex(ValueError,'not at the plot edge'):reconstruct_candidates(mask,{'status':'estimated','matrix':np.eye(3)})
 def test_bad_mapping_refused(self):
  mask=self.make();geometry={'status':'estimated','matrix':np.eye(3)}
  with self.assertRaises(ValueError):intensity_rows(mask,geometry,{'candidate_coordinates':[],'calibration':{}},[1])
if __name__=='__main__':unittest.main()
