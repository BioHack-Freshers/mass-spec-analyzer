import csv
import io
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

from PIL import Image, ImageDraw, ImageFont
from biohack.danylo.pipeline import main, process_one, select_images


class PipelineTests(unittest.TestCase):
    def test_select_images(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in ('001.png', '002.jpg', 'readme.txt'):
                (folder / name).touch()
            self.assertEqual([p.name for p in select_images(folder, '001', False, False)], ['001.png'])
            self.assertEqual(len(select_images(folder, None, True, False)), 2)
            with self.assertRaises(ValueError):
                select_images(folder, 'missing', False, False)
            (folder / '001.jpg').touch()
            with self.assertRaises(ValueError):
                select_images(folder, '001', False, False)

    def test_failed_images_do_not_enter_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            previous = Path.cwd()
            try:
                os.chdir(tmp)
                image_dir = Path('images'); image_dir.mkdir()
                (image_dir / 'good.png').touch(); (image_dir / 'bad.png').touch()
                def process(path, threshold):
                    if path.name == 'bad.png': raise ValueError('synthetic failure')
                    return [123.45], 0
                with patch('sys.argv', ['pipeline', 'images', '--all']), \
                     patch('biohack.danylo.pipeline.shutil.which', return_value='/tesseract'), \
                     patch('biohack.danylo.pipeline.process_one', side_effect=process), \
                     patch('sys.stdout', new_callable=io.StringIO), \
                     patch('sys.stderr', new_callable=io.StringIO) as err:
                    with self.assertRaises(SystemExit) as e: main()
                    self.assertEqual(e.exception.code, 1)
                    self.assertIn('synthetic failure', err.getvalue())
                paths = list(Path('cache/mz_results').glob('*.csv'))
                self.assertEqual(len(paths), 1)
                with paths[0].open(newline='') as f:
                    self.assertEqual(list(csv.reader(f)), [['image', 'mz'], ['good.png', '123.4500']])
            finally:
                os.chdir(previous)

    def test_synthetic_end_to_end(self):
        font = Path('/System/Library/Fonts/Supplemental/Arial.ttf')
        if not shutil.which('tesseract') or not font.is_file():
            self.skipTest('requires local Tesseract and Arial font')
        with tempfile.TemporaryDirectory() as tmp:
            previous = Path.cwd()
            try:
                os.chdir(tmp)
                image = Image.new('RGB', (900, 500), 'white')
                draw = ImageDraw.Draw(image)
                font = ImageFont.truetype(str(font), 24)
                draw.line((100,40,100,370), fill='black', width=2)
                draw.line((100,370,800,370), fill='black', width=2)
                for x, value in [(200,100), (350,150), (500,200), (650,250), (800,300)]:
                    draw.line((x,370,x,376), fill='black', width=2)
                    draw.text((x,383), str(value), font=font, fill='black', anchor='mt')
                for x, top in [(275,180), (425,130), (575,210)]:
                    draw.line((x,top,x,369), fill='black', width=2)
                path = Path('synthetic.png'); image.save(path)
                values, excluded = process_one(path, 20)
                self.assertEqual(excluded, 0)
                self.assertEqual(len(values), 3)
                for actual, expected in zip(values, [125,175,225]):
                    self.assertAlmostEqual(actual, expected, delta=0.3)
            finally:
                os.chdir(previous)

if __name__ == '__main__': unittest.main()
