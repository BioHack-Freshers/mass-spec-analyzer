import unittest
import numpy as np
from PIL import Image
from biohack.danylo.ocr_recovery import (preprocessing_variants, find_axis_ticks, parse_words,
                                   match_labels_to_ticks, robust_fit)


class OCRRecoveryTests(unittest.TestCase):
    def test_preprocessing_retains_dimensions_and_decimal(self):
        a=np.full((30, 80),255,np.uint8);a[20:22,25:27]=0
        out=preprocessing_variants(Image.fromarray(a))
        self.assertEqual(out['adaptive'][0].size,(80,30))
        self.assertEqual(np.asarray(out['adaptive'][0])[20,25],0)
        self.assertEqual(out['gray_2x'][0].size,(160,60))

    def test_detect_ticks_and_match_scaled_ocr(self):
        mask=np.zeros((60,120),np.uint8)
        mask[20,10:111]=1
        for x in (20,60,100): mask[20:28,x]=1
        ticks=find_axis_ticks(mask,20,10,110)
        self.assertEqual([x for x,_ in ticks],[20,60,100])
        rows='left\ttop\twidth\theight\tconf\ttext\n30\t60\t20\t20\t96\t10.5\n110\t60\t20\t20\t96\t20.5\n190\t60\t20\t20\t96\t30.5\n'
        words=parse_words(rows,(0,0),2)
        points=match_labels_to_ticks(words,ticks,np.eye(3))
        fit=robust_fit(points)
        self.assertAlmostEqual(fit['slope_mz_per_pixel'], .25)
        self.assertAlmostEqual(fit['intercept_mz'],5.5)

    def test_outlier_and_two_point_guard(self):
        points=[{'x':x,'mz':y,'confidence':95,'tick_distance':0} for x,y in [(10,100),(20,200),(30,300),(40,400),(25,999)]]
        fit=robust_fit(points)
        self.assertEqual(len(fit['labels']),4)
        fit2=robust_fit(points[:2]);self.assertEqual(fit2['confidence'],'low_two_point')
        with self.assertRaises(ValueError): robust_fit([points[0],dict(points[1],confidence=40)])

    def test_malformed_ocr_and_decimal(self):
        tsv = ('left\ttop\twidth\theight\tconf\ttext\n'
               '10\t4\t20\t8\t95\t100.25\n'
               '10\t4\t20\t8\t95\t100..25\n'
               'bad\t4\t20\t8\t95\t12.1\n'
               '10\t4\t20\t8\t-1\t300\n'
               '10\t4\t20\t8\t95\tfoo\n')
        words = parse_words(tsv, (0, 0), 1)
        self.assertEqual([p['mz'] for p in words], [100.25])

    def test_no_tick_rejected(self):
        self.assertEqual(match_labels_to_ticks([{'label_x':1,'mz':10}],[],np.eye(3)),[])

if __name__ == '__main__': unittest.main()
