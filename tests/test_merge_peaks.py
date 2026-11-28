"""Tests for biohack.merge_peaks using tiny synthetic inputs only."""

import json
import tempfile
import unittest
from pathlib import Path

from biohack.merge_peaks import (
    COND_AXIS_COLLAPSED,
    COND_STRONG_MISMATCH,
    Settings,
    main,
    merge,
    normalise,
    read_mgf,
    read_pairs,
)


class MergePeaksTests(unittest.TestCase):
    def test_collapsed_kenzo_axis_uses_danylo(self):
        kenzo = {"0100": [(1.2, 1.0), (3.4, 0.5)]}
        danylo = {"0100": [(150.0, 100.0), (210.0, 40.0)]}
        result = merge(kenzo, danylo)
        self.assertIn(COND_AXIS_COLLAPSED, result.flagged["0100"]["conditions"])
        self.assertEqual({s for _, _, s in result.peaks["0100"]}, {"danylo"})
        self.assertEqual([mz for mz, _, _ in result.peaks["0100"]], [150.0, 210.0])
        self.assertEqual(result.unresolved, [])

    def test_mis_scaled_kenzo_uses_danylo(self):
        # Kenzo's m/z values are off by a factor of two, so none of Danylo's
        # strong peaks have a Kenzo peak within tolerance.
        kenzo = {"0200": [(200.0, 1.0), (400.0, 0.3), (600.0, 0.2)]}
        danylo = {"0200": [(100.0, 90.0), (150.0, 100.0), (300.0, 25.0)]}
        result = merge(kenzo, danylo)
        self.assertEqual(result.flagged["0200"]["conditions"], [COND_STRONG_MISMATCH])
        self.assertEqual({s for _, _, s in result.peaks["0200"]}, {"danylo"})

    def test_kenzo_missing_tallest_peak_stays_kenzo(self):
        # Like spectrum 1102: Kenzo misses the base peak but matches the rest.
        # Strong Danylo peaks: 300, 150, 200, 250 -> 3 of 4 matched (0.75).
        kenzo = {"1102": [(150.0, 0.6), (200.0, 0.3), (250.0, 0.25), (480.0, 0.05)]}
        danylo = {"1102": [(300.0, 100.0), (150.0, 60.0), (200.0, 30.0), (251.0, 25.0), (480.0, 5.0)]}
        result = merge(kenzo, danylo)
        self.assertNotIn("1102", result.flagged)
        self.assertEqual({s for _, _, s in result.peaks["1102"]}, {"kenzo"})
        self.assertEqual([mz for mz, _, _ in result.peaks["1102"]], [150.0, 200.0, 250.0, 480.0])

    def test_stacked_panel_ids_stay_kenzo(self):
        kenzo = {
            "0815a": [(120.0, 1.0), (180.0, 0.5)],
            "0815b": [(130.0, 0.9), (190.0, 1.0)],
            "0815c": [(140.0, 0.2), (210.0, 0.4)],
        }
        result = merge(kenzo, {})
        self.assertEqual(sorted(result.peaks), ["0815a", "0815b", "0815c"])
        for sid in result.peaks:
            self.assertEqual({s for _, _, s in result.peaks[sid]}, {"kenzo"})
        self.assertEqual(result.flagged, {})

    def test_normalisation_base_peak_is_100(self):
        kenzo = {"0300": [(101.23456, 0.25), (250.0, 0.5), (99.0, 0.1234)]}
        result = merge(kenzo, {})
        peaks = result.peaks["0300"]
        self.assertEqual([mz for mz, _, _ in peaks], [99.0, 101.2346, 250.0])
        self.assertEqual([rel for _, rel, _ in peaks], [24.68, 50.0, 100.0])
        self.assertEqual(max(rel for _, rel, _ in peaks), 100.0)
        self.assertEqual(normalise([(1.0, 0.0)]), [])

    def test_unresolved_cases(self):
        kenzo = {
            "0400": [(1.5, 1.0)],   # collapsed axis, no Danylo data
            "0401": [],             # zero peaks, no Danylo data
        }
        result = merge(kenzo, {})
        self.assertEqual(sorted(result.unresolved), ["0400", "0401"])
        self.assertNotIn("0400", result.peaks)
        self.assertNotIn("0401", result.peaks)
        self.assertEqual(result.flagged["0400"]["conditions"], [COND_AXIS_COLLAPSED])

    def test_unsplit_danylo_reading_of_stacked_image_is_skipped(self):
        # Danylo reads stacked image 0815 as one mixed spectrum; Kenzo split it.
        kenzo = {"0815a": [(120.0, 1.0)], "0815b": [(130.0, 1.0)]}
        danylo = {"0815": [(125.0, 100.0)]}
        result = merge(kenzo, danylo)
        self.assertEqual(sorted(result.peaks), ["0815a", "0815b"])
        self.assertEqual(result.danylo_skipped_stacked, ["0815"])
        self.assertEqual(result.danylo_only_ids, [])

    def test_danylo_only_id_uses_danylo(self):
        result = merge({"0500": [(120.0, 1.0)]}, {"0501": [(130.0, 50.0), (140.0, 100.0)]})
        self.assertEqual(result.danylo_only_ids, ["0501"])
        self.assertEqual({s for _, _, s in result.peaks["0501"]}, {"danylo"})
        self.assertEqual([rel for _, rel, _ in result.peaks["0501"]], [50.0, 100.0])

    def test_thresholds_are_settings(self):
        kenzo = {"0600": [(150.0, 1.0)]}
        danylo = {"0600": [(150.0, 100.0), (210.0, 40.0)]}
        # With a huge tolerance the strong peaks count as matched, so Kenzo stays.
        result = merge(kenzo, danylo, Settings(match_tol=1000.0))
        self.assertEqual({s for _, _, s in result.peaks["0600"]}, {"kenzo"})

    def test_cli_writes_csv_and_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            mgf = tmp / "k.mgf"
            mgf.write_text(
                "BEGIN IONS\nTITLE=0700\nPEPMASS=300\n120.0 1.0\n150.0 0.5\nEND IONS\n"
                "BEGIN IONS\nTITLE=0701\n2.0 1.0\nEND IONS\n",
                encoding="utf-8",
            )
            pairs = tmp / "d.csv"
            pairs.write_text(
                "spectrum_id,mz,rel_intensity\n0701,250.0,100\n0701,260.0,30\n",
                encoding="utf-8",
            )
            out = tmp / "merged.csv"
            self.assertEqual(main(["--kenzo", str(mgf), "--danylo", str(pairs), "-o", str(out)]), 0)
            lines = out.read_text().splitlines()
            self.assertEqual(lines[0], "spectrum_id,mz,rel_intensity,source")
            self.assertEqual(lines[1], "0700,120.0,100.0,kenzo")
            self.assertEqual(lines[2], "0700,150.0,50.0,kenzo")
            self.assertEqual(lines[3], "0701,250.0,100.0,danylo")
            summary = json.loads((tmp / "merged.csv.summary.json").read_text())
            self.assertEqual(summary["peaks_by_source"], {"danylo": 2, "kenzo": 2})
            self.assertEqual(summary["unresolved"], [])
            self.assertIn("0701", summary["flagged"])

    def test_readers(self):
        with tempfile.TemporaryDirectory() as tmp:
            mgf = Path(tmp) / "a.mgf"
            mgf.write_text("BEGIN IONS\nTITLE=0001\nFORMULA=C1\n10.5 0.2\nEND IONS\n", encoding="utf-8")
            self.assertEqual(read_mgf(mgf), {"0001": [(10.5, 0.2)]})
            csv_path = Path(tmp) / "p.csv"
            csv_path.write_text("spectrum_id,mz,rel_intensity\n0002,1.0,2.0\n", encoding="utf-8")
            self.assertEqual(read_pairs(csv_path), {"0002": [(1.0, 2.0)]})


if __name__ == "__main__":
    unittest.main()
