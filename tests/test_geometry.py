import unittest
import numpy as np
from PIL import Image, ImageDraw
from biohack.danylo.binarize import binarize_rgb
from biohack.danylo.geometry import estimate_correction, transform_points


def synthetic(width, height, degrees, shear):
    # Generate axis and peak coordinates in ideal space, then transform the
    # vectors and rasterize them: no interpolation of the original image.
    angle = np.deg2rad(degrees)
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    distortion = rotation @ np.array([[1., shear], [0., 1.]])
    center = np.array([width / 2, height / 2])
    def distort(points):
        return (np.asarray(points) - center) @ distortion.T + center
    image = Image.new('RGB', (width, height), 'white')
    draw = ImageDraw.Draw(image)
    x0, x1, y0, y1 = width*.15, width*.85, height*.15, height*.85
    for a, b in [((x0,y0),(x0,y1)), ((x0,y1),(x1,y1))]:
        points=distort([a,b]); draw.line([tuple(p) for p in points],fill='black',width=1)
    peaks=[]
    for fraction, height_fraction in [(0.25,.25),(.45,.5),(.65,.35),(.8,.65)]:
        base=(x0+(x1-x0)*fraction,y1); tip=(base[0],y1-(y1-y0)*height_fraction)
        points=distort([base,tip]); draw.line([tuple(p) for p in points],fill='black',width=1)
        peaks.append((base,tip))
    return binarize_rgb(np.asarray(image)), distortion, distort, peaks


class GeometryTests(unittest.TestCase):
    def test_synthetic_geometry(self):
        rng=np.random.default_rng(42)
        for width,height in [(400,300),(800,500),(1000,700)]:
            for degrees,shear in [(0,0)]+[(float(rng.uniform(-5,5)),float(rng.uniform(-.08,.08))) for _ in range(4)]:
                with self.subTest(size=(width,height), degrees=degrees,shear=shear):
                    mask, distortion, distort, peaks=synthetic(width,height,degrees,shear)
                    result=estimate_correction(mask)
                    h=float(np.rad2deg(np.arctan2(distortion[1,0],distortion[0,0])))
                    v=float(np.rad2deg(np.arctan2(distortion[0,1],distortion[1,1])))
                    self.assertLess(abs(result['horizontal_angle_degrees']-h),.4)
                    self.assertLess(abs(result['vertical_deviation_degrees']-v),.4)
                    points=np.asarray([p for peak in peaks for p in peak])
                    source=distort(points)
                    corrected=transform_points(source,result['matrix'])
                    recovered=transform_points(corrected,result['inverse_matrix'])
                    np.testing.assert_allclose(source,recovered,atol=1e-9)
                    offsets=corrected-corrected[0]; expected=points-points[0]
                    self.assertLess(np.max(np.abs(offsets-expected)),3.0)
                    # Line-length intensity is preserved by this unit-axis affine model.
                    lengths=np.linalg.norm(corrected[1::2]-corrected[::2],axis=1)
                    actual=np.linalg.norm(points[1::2]-points[::2],axis=1)
                    self.assertLess(np.max(np.abs(lengths-actual)),1.0)
                    if degrees==0 and shear==0:
                        self.assertEqual(result['mode'],'identity')
                        np.testing.assert_array_equal(result['matrix'],np.eye(3))

    def test_empty_mask_fails(self):
        with self.assertRaises(ValueError): estimate_correction(np.zeros((100,100),dtype=np.uint8))

if __name__ == '__main__': unittest.main()
