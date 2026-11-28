import unittest
import numpy as np
from biohack.stage4_ranking import rank_baselines


def segment(x,y,rgb=(20,20,20),tilt=0):
    return {'bottom_x':x,'bottom_y':y,'top_x':x,'top_y':y-90,'rgb':rgb,'continuity':1.,'tilt':tilt}

class RankingTests(unittest.TestCase):
    def test_correct_baseline_supported_by_ticks_and_colour(self):
        segments=[segment(x,200) for x in (20,70,120,170,220)] + [segment(x,100,rgb=(20*x%255,10,80),tilt=x/1000) for x in (20,70,120)]
        hypotheses=[{'slope':0,'intercept':100,'segment_indices':[5,6,7]}, {'slope':0,'intercept':200,'segment_indices':[0,1,2,3,4]}]
        ticks=[{'x':x,'y':200,'mz':mz} for x,mz in [(20,100),(120,200),(220,300)]]
        result=rank_baselines(hypotheses,segments,(250,250),tick_matches=ticks,panel_bounds=(0,0,250,230))
        self.assertEqual(result[0]['intercept'],200)
        self.assertGreater(result[0]['score_gap'],0)
        self.assertAlmostEqual(result[0]['features']['T'],1)
        self.assertTrue(all(0 <= v['score'] <= 1 for v in result))

    def test_missing_tick_is_not_agreement_and_alternatives_survive(self):
        seg=[segment(x,200) for x in (20,70,120)]
        result=rank_baselines([{'slope':0,'intercept':200,'segment_indices':[0,1,2]}],seg,(250,250))
        self.assertIsNone(result[0]['features']['T'])
        self.assertIn('T',result[0]['missing_evidence'])
        self.assertIsNone(result[0]['score_gap'])

    def test_bad_weights_rejected(self):
        with self.assertRaises(ValueError):rank_baselines([],[],(10,10),weights={'E':1})

if __name__ == '__main__': unittest.main()
