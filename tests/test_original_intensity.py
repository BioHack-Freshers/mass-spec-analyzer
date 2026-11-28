import unittest
import os
import sys
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from biohack.danylo.original_intensity import match_original_masses, calculate_reviewed_intensities

class OriginalIntensityTests(unittest.TestCase):
    def test_unique_coordinate_match_and_no_forced_nearest(self):
        points = [{'original_base_x': 10., 'original_base_y': 20., 'height_pixels': 8.},
                  {'original_base_x': 30., 'original_base_y': 20., 'height_pixels': 4.}]
        calibration = {'slope_mz_per_pixel': 0.5, 'intercept_mz': 100}
        matched, issues = match_original_masses([105., 115., 111.], points, calibration, np.eye(3))
        self.assertEqual([x['mz'] for x in matched], [105.,115.])
        self.assertEqual(len(issues), 1)
        with self.assertRaises(ValueError):
            calculate_reviewed_intensities({'candidates':matched, 'unmatched':issues},
                linear_scale_verified=True, verified_candidates=True, untruncated_max=True)

    def test_unverified_scale_cannot_normalize(self):
        audit = {'candidates':[{'height_pixels': 10.}], 'unmatched':[]}
        with self.assertRaises(ValueError):
            calculate_reviewed_intensities(audit, linear_scale_verified=False,
                verified_candidates=True, untruncated_max=True)

    def test_batch_records_failures_and_resumes(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            batch=root/'batch.csv'
            batch.write_text('image,mz\n0001.png,73.1\n0002.png,81.2\n')
            env=os.environ.copy()
            env['PYTHONPATH']=str(Path(__file__).resolve().parents[1]/'src')
            command=[sys.executable,'-m','biohack.danylo.original_intensity','--batch-csv',str(batch),
                     '--images',str(root/'missing')]
            first=subprocess.run(command,cwd=root,env=env,capture_output=True,text=True,check=True)
            self.assertIn('unresolved 2',first.stdout)
            results=list((root/'cache/original_intensity_audit').glob('*/*.json'))
            self.assertEqual(len(results),2)
            second=subprocess.run(command,cwd=root,env=env,capture_output=True,text=True,check=True)
            self.assertIn('cached 2',second.stdout)

    def test_ambiguous_match_rejected(self):
        points=[{'original_base_x':10.,'original_base_y':20.} for _ in range(2)]
        matched, issues=match_original_masses([110.], points,
            {'slope_mz_per_pixel':1., 'intercept_mz':100.},np.eye(3))
        self.assertEqual(matched, []); self.assertEqual(len(issues), 1)

if __name__=='__main__': unittest.main()
