"""Run the image extractor over a folder of figures and write an MGF."""

from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .extract import extract_image
from .inputs import DATA_NOTE, require
from .spectra import Spectrum, write_mgf

IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg"}


def _one(job: tuple[str, bool, bool]) -> tuple[str, list[Spectrum], str | None]:
    path, printed_only, share_fields = job
    try:
        return (
            path,
            extract_image(path, printed_only=printed_only, share_fields=share_fields),
            None,
        )
    except Exception:  # a single bad figure must not sink the run
        return path, [], traceback.format_exc(limit=3)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-extract")
    ap.add_argument("images", help="folder of spectrum images (or a single image)")
    ap.add_argument("-o", "--out", default="submission_files/spectra.mgf")
    ap.add_argument("-j", "--jobs", type=int, default=0, help="0 = all cores")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--calibration", default="outputs/calibration.json")
    ap.add_argument(
        "--printed-only",
        action="store_true",
        help=(
            "write only header fields the picture itself stated: no "
            "precursor taken from the heaviest peak, no polarity worked out "
            "from a printed formula, no setting shared between the panels "
            "of one figure"
        ),
    )
    ap.add_argument(
        "--no-share-instrument-fields",
        dest="share_fields",
        action="store_false",
        help=(
            "do not copy a collision energy, ionisation or source file "
            "printed once at the top of a stacked figure down to its other "
            "panels. On by default, because the answer key gives all three "
            "panels of its own stacked example the collision energy the "
            "figure prints once"
        ),
    )
    ap.add_argument(
        "--cache",
        default="",
        help=(
            "directory to keep one file of results per image in. A run given "
            "a cache skips the images it has already read, so a run that is "
            "interrupted can be started again and will carry on"
        ),
    )
    ap.add_argument(
        "--batch",
        type=int,
        default=16,
        help=(
            "read this many images per pool of workers, then start fresh "
            "ones (0 = one pool for the whole run). The largest figures in "
            "the pile are 50 megapixels and peak near 2 GB each; a worker "
            "that reads several in a row does not hand that memory back, "
            "and the container kills the run when the total gets too big"
        ),
    )
    args = ap.parse_args(argv)

    src = require(args.images, "the folder of spectrum images", note=DATA_NOTE)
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
    failures = 0

    cache = Path(args.cache) if args.cache else None
    suffix = ".printed-only.pkl" if args.printed_only else ".pkl"

    def cached(p: Path) -> Path | None:
        return (cache / (p.name + suffix)) if cache else None

    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    todo = [p for p in paths if not (cache and cached(p).exists())]
    done_already = len(paths) - len(todo)
    if done_already:
        print(f"  {done_already} of {len(paths)} images already in {cache}", flush=True)

    fresh: dict[str, list[Spectrum]] = {}
    batch = args.batch if args.batch > 0 else len(todo) or 1
    i = 0
    for start in range(0, len(todo), batch):
        slice_ = todo[start : start + batch]
        # A pool of its own per batch, so the memory the big figures take is
        # handed back to the container between batches rather than held
        # until the run ends.
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for path, spectra, err in pool.map(
                _one,
                [(str(p), args.printed_only, args.share_fields) for p in slice_],
                chunksize=1,
            ):
                i += 1
                if err:
                    failures += 1
                    print(f"[warn] {path}\n{err}", file=sys.stderr)
                if cache:
                    # written as the run goes, so an interrupted run loses
                    # only the image it was reading
                    tmp = cached(Path(path)).with_suffix(".part")
                    tmp.write_bytes(pickle.dumps(spectra))
                    tmp.replace(cached(Path(path)))
                else:
                    fresh[path] = spectra
                if i % 50 == 0 or i == len(todo):
                    rate = i / max(time.time() - started, 1e-9)
                    print(
                        f"  {i}/{len(todo)} images read this run "
                        f"({done_already + i}/{len(paths)} total), "
                        f"{rate:.1f} img/s",
                        flush=True,
                    )

    results: list[Spectrum] = []
    for p in paths:
        if cache:
            f = cached(p)
            if f.exists():
                results.extend(pickle.loads(f.read_bytes()))
        else:
            results.extend(fresh.get(str(p), []))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    n = write_mgf(out, results)
    empty = sum(1 for s in results if len(s.mz) == 0)
    print(f"wrote {n} spectra to {out} ({empty} empty, {failures} images failed)")
    derived: dict[str, int] = {}
    for s in results:
        for f in s.diagnostics.get("derived_fields", []):
            derived[f] = derived.get(f, 0) + 1
    if derived:
        print(
            "  of those fields, these were worked out rather than read: "
            + ", ".join(f"{k} {v}" for k, v in sorted(derived.items()))
            + "  (re-run with --printed-only to leave them out)",
            flush=True,
        )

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
