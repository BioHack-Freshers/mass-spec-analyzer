"""Run the image extractor over a folder of figures and write an MGF."""

from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .extract import extract_image
from .spectra import Spectrum, write_mgf

IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg"}


def _one(path: str) -> tuple[str, list[Spectrum], str | None]:
    try:
        return path, extract_image(path), None
    except Exception:  # a single bad figure must not sink the run
        return path, [], traceback.format_exc(limit=3)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-extract")
    ap.add_argument("images", help="folder of spectrum images (or a single image)")
    ap.add_argument("-o", "--out", default="submission_files/spectra.mgf")
    ap.add_argument("-j", "--jobs", type=int, default=0, help="0 = all cores")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--calibration", default="outputs/calibration.json")
    args = ap.parse_args(argv)

    src = Path(args.images)
    if src.is_dir():
        paths = sorted(p for p in src.iterdir() if p.suffix.lower() in IMAGE_SUFFIXES)
    else:
        paths = [src]
    if args.limit:
        paths = paths[: args.limit]
    if not paths:
        print(f"no images found in {src}", file=sys.stderr)
        return 1

    jobs = args.jobs or None
    started = time.time()
    results: list[Spectrum] = []
    failures = 0
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for i, (path, spectra, err) in enumerate(
            pool.map(_one, [str(p) for p in paths], chunksize=4), start=1
        ):
            if err:
                failures += 1
                print(f"[warn] {path}\n{err}", file=sys.stderr)
            results.extend(spectra)
            if i % 50 == 0 or i == len(paths):
                rate = i / max(time.time() - started, 1e-9)
                print(
                    f"  {i}/{len(paths)} images, {len(results)} spectra, "
                    f"{rate:.1f} img/s",
                    flush=True,
                )

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    n = write_mgf(out, results)
    empty = sum(1 for s in results if len(s.mz) == 0)
    print(f"wrote {n} spectra to {out} ({empty} empty, {failures} images failed)")

    # Where a figure printed an exact mass above a peak, we know what that
    # peak's mass really is. Comparing it against what the tick-calibrated
    # axis predicted measures our reading error on the actual dataset,
    # rather than on the eight worked-example spectra. Written separately
    # from the MGF, which must carry only what the pictures printed.
    calib = {
        s.title: s.diagnostics["calibration_residuals"]
        for s in results
        if s.diagnostics.get("calibration_residuals")
    }
    cal_path = Path(args.calibration)
    cal_path.parent.mkdir(parents=True, exist_ok=True)
    cal_path.write_text(json.dumps(calib))
    flat = [v for vs in calib.values() for v in vs]
    if flat:
        flat_sorted = sorted(flat)
        mid = flat_sorted[len(flat_sorted) // 2]
        p90 = flat_sorted[int(len(flat_sorted) * 0.9)]
        within = sum(1 for v in flat if v <= 0.5) / len(flat)
        print(
            f"axis check: {len(flat)} printed labels across {len(calib)} spectra, "
            f"median error {mid:.3f}, 90th pct {p90:.3f}, "
            f"{within:.1%} within 0.5 m/z"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
