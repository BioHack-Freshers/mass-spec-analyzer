import unittest
import numpy as np
from PIL import Image, ImageDraw
from biohack.resource_regions import detect_endpoint_baselines_striped, temporary_binary_mask
from biohack.binarize import binarize_rgb


class ResourceRegionTests(unittest.TestCase):
    def test_strips_keep_original_coordinates_and_baseline(self):
        image = Image.new('RGB', (500, 260), 'white')
        draw = ImageDraw.Draw(image)
        for x, top in [(70, 100), (170, 80), (270, 110), (370, 90), (440, 120)]:
            draw.line((x, top, x, 220), fill='black', width=1)
        original = np.asarray(image).copy()
        segments, baselines, meta = detect_endpoint_baselines_striped(
            image, core_width=100, max_tile_pixels=300_000, min_length=20)
        self.assertGreaterEqual(meta['strips'], 5)
        self.assertEqual(meta['source_shape'], [260, 500])
        self.assertEqual(meta['pixel_coordinates'], 'original')
        self.assertTrue(baselines)
        self.assertAlmostEqual(baselines[0]['intercept'], 220, delta=2)
        self.assertGreaterEqual(baselines[0]['support'], 4)
        self.assertTrue(any(abs(s['bottom_x']-370) < 3 for s in segments))
        np.testing.assert_array_equal(np.asarray(image), original)

    def test_disk_backed_mask_matches_full_image(self):
        rng = np.random.default_rng(5)
        pixels = rng.integers(0, 256, (29, 33, 3), dtype=np.uint8)
        image = Image.fromarray(pixels)
        with temporary_binary_mask(image, threshold=20, strip_height=7) as mask:
            self.assertEqual(mask.shape, (29, 33))
            np.testing.assert_array_equal(mask, binarize_rgb(pixels, 20))

    def test_resource_limits_never_silently_drop_tiles(self):
        image = Image.new('RGB', (300, 200), 'black')
        with self.assertRaisesRegex(ValueError, 'resource limit'):
            detect_endpoint_baselines_striped(image, core_width=70, max_tile_foreground=50)
        with self.assertRaisesRegex(ValueError, 'resource cap'):
            detect_endpoint_baselines_striped(image, max_tile_pixels=10)


if __name__ == '__main__': unittest.main()
