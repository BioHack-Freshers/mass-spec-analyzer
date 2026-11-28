import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree
from biohack.spectrum_plots import render_spectrum_plots


class SpectrumPlotTests(unittest.TestCase):
    def test_synthetic_plots_preserve_data(self):
        Path('cache').mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir='cache') as d:
            root=Path(d)
            paths=render_spectrum_plots([(100.,100.),(200.,50.)],[(100.02,100.),(300.,25.)],root,'0001a')
            self.assertEqual(set(paths),{'reconstruction','mirror'})
            text=paths['mirror'].read_text()
            self.assertIn('100.02000 m/z; 100.00%',text)
            self.assertIn('200.00000 m/z; 50.00%',text)
            self.assertIn('0001a',text)
            ElementTree.fromstring(text)
            with self.assertRaises(FileExistsError):
                render_spectrum_plots([(1.,100.)],[(2.,100.)],root,'0001a')

    def test_invalid_values_rejected(self):
        with self.assertRaises(ValueError):
            render_spectrum_plots([(1.,100.)],[(float('nan'),10.)],Path('cache/invalid'),'0001')


if __name__ == '__main__': unittest.main()
