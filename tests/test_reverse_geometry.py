import unittest
import numpy as np
from PIL import Image, ImageDraw
from biohack.danylo.binarize import binarize_rgb
from biohack.danylo.reverse_geometry import detect_endpoint_baselines, find_baselines


def draw_spectrum(*, grid=False, border=False, panels=1, angle=0, shear=0, color='black'):
    w,h=480,360
    im=Image.new('RGB',(w,h),'white'); d=ImageDraw.Draw(im)
    t=np.deg2rad(angle)
    def p(x,y):
        x,y=x+shear*(y-h/2),y
        return round(np.cos(t)*(x-w/2)-np.sin(t)*(y-h/2)+w/2),round(np.sin(t)*(x-w/2)+np.cos(t)*(y-h/2)+h/2)
    bases=[300] if panels==1 else [140,310]
    for base in bases:
        for x,length in [(100,72),(165,105),(230,42),(300,90),(370,60)]:
            d.line([p(x,base),p(x,base-length)],fill=color,width=1)
        if grid:
            for gy in (base-20,base-40,base-60):d.line([p(55,gy),p(425,gy)],fill='black',width=1)
        if border:
            d.line([p(55,base),p(425,base)],fill='black',width=1)
            d.line([p(55,base),p(55,max(10,base-125))],fill='black',width=1)
    a=np.asarray(im);return binarize_rgb(a),a,bases


class ReverseGeometryTests(unittest.TestCase):
    def test_no_axis_and_colored(self):
        for colour in ['black',(0,80,180)]:
            mask,rgb,_=draw_spectrum(color=colour)
            seg,b=detect_endpoint_baselines(mask,rgb,min_length=25)
            self.assertGreaterEqual(len(b),1)
            self.assertAlmostEqual(b[0]['intercept'],300,delta=3)
            self.assertGreaterEqual(b[0]['support'],4)
            self.assertIsNotNone(seg[0]['rgb'])

    def test_grid_border(self):
        mask,rgb,_=draw_spectrum(grid=True,border=True)
        seg,b=detect_endpoint_baselines(mask,rgb,min_length=25)
        self.assertEqual(len(b),1)
        self.assertEqual(b[0]['support'],5)
        self.assertEqual(sum(p['possible_border_or_axis'] for p in seg),1)
        self.assertTrue(any(abs(x['intercept']-300)<4 for x in b))

    def test_stacked(self):
        mask,rgb,_=draw_spectrum(panels=2)
        _,b=detect_endpoint_baselines(mask,rgb,min_length=25)
        self.assertTrue(any(abs(x['intercept']-140)<4 for x in b))
        self.assertTrue(any(abs(x['intercept']-310)<4 for x in b))

    def test_rotated_sheared(self):
        mask,rgb,_=draw_spectrum(angle=3,shear=.04)
        _,b=detect_endpoint_baselines(mask,rgb,min_length=25)
        self.assertEqual(len(b),1)
        self.assertAlmostEqual(b[0]['slope'],np.tan(np.deg2rad(3)),delta=.025)
        # Compare the actual baseline at the middle of the image.
        self.assertAlmostEqual(b[0]['slope']*240+b[0]['intercept'],300,delta=5)

    def test_short_and_closely_spaced_peaks(self):
        mask=np.zeros((200,300),dtype=np.uint8)
        for x,height in [(80,80),(140,90),(205,80),(210,65),(235,12)]:
            mask[160-height:161,x]=1
        segments, baselines=detect_endpoint_baselines(mask,min_length=8)
        self.assertTrue(baselines)
        for x in (205,210,235):
            self.assertTrue(any(abs(item['bottom_x']-x)<1 for item in segments))

    def test_reject_fewer_than_three(self):
        self.assertEqual(find_baselines([{'bottom_x':1,'bottom_y':10},{'bottom_x':100,'bottom_y':10}],200),[])

if __name__=='__main__':unittest.main()
