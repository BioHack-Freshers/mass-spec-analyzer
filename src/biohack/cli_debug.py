"""Draw what the extractor saw on top of a figure.

Useful when a style misbehaves, and the quickest way to show somebody that
the reader is doing real work rather than guessing.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from PIL import Image, ImageDraw

from . import axes, layout, metadata, peaks, raster


def annotate(path: str | Path, out_path: str | Path) -> dict:
    r = raster.deskew(raster.load(path))
    L = layout.analyse(r)
    axis = axes.calibrate_x(r, L)
    im = Image.fromarray(r.rgb).convert("RGB")
    d = ImageDraw.Draw(im)

    info = {"panels": len(L.panels), "ticks": len(L.xticks), "spectra": []}
    for i, panel in enumerate(L.panels):
        d.rectangle(
            [panel.left, panel.top, panel.right, panel.baseline],
            outline=(255, 0, 255),
            width=2,
        )
        base = panel.top + peaks.stem_baseline(r, panel)
        d.line([panel.left, base, panel.right, base], fill=(0, 160, 255), width=1)
        for x in L.xticks:
            d.line([x, base + 2, x, base + 14], fill=(255, 140, 0), width=2)
        if axis is None:
            continue
        pk, _, _resid = peaks.extract_peaks(r, panel, axis)
        for p in pk:
            x = (p.mz - axis.intercept) / axis.slope
            colour = (0, 170, 0) if p.labelled else (220, 0, 0)
            d.line([x, base, x, base - 14], fill=colour, width=2)
        header = metadata.read(r, panel)
        info["spectra"].append(
            {
                "panel": i,
                "n_peaks": len(pk),
                "labelled": sum(1 for p in pk if p.labelled),
                "precursor": header.precursor_mz,
                "polarity": header.polarity,
                "collision_energy": header.collision_energy,
                "formula": header.formula,
                "header_text": header.raw_lines,
            }
        )
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    im.save(out_path)
    return info


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-debug")
    ap.add_argument("images", nargs="+")
    ap.add_argument("-o", "--out-dir", default="outputs/debug")
    args = ap.parse_args(argv)
    for p in args.images:
        out = Path(args.out_dir) / (Path(p).stem + "_debug.png")
        info = annotate(p, out)
        print(f"{p} -> {out}")
        print(f"   {info}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
