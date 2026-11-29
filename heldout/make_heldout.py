"""Render an independent held-out test set of MS/MS spectrum figures.

Every spectrum here is invented: random fragment masses under a random
precursor, so nothing comes from any spectral library. The figures vary the
things a real pile varies (size, dpi, font, tick direction, label
orientation, stacked panels, header dialect, small tilt, JPEG) and the true
peaks and printed header fields are written to truth.mgf.

Only fields that are actually PRINTED on a figure go into truth.mgf, which is
how the organisers score the header.

    python make_heldout.py OUT_DIR [--n 14] [--seed 2026]
"""

from __future__ import annotations

import argparse
import io
import random
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

INDEPENDENT_AXES = False  # set by --independent-axes
BLACK = False
FONTS = ["DejaVu Sans", "DejaVu Serif", "STIXGeneral", "DejaVu Sans Mono"]
FORMULAS = ["C12H18N2O", "C15H10O5", "C20H25N3O", "C9H11NO3", "C17H19NO3",
            "C22H28N2O5", "C10H12N5O6P", "C14H22N2O3", "C18H32O16", "C11H14N2"]


def invent_spectrum(rng: random.Random):
    precursor = round(rng.uniform(150, 720), 4)
    n = rng.choice([4, 6, 8, 11, 15, 22, 35])
    lo = rng.uniform(40, 70)
    mz = sorted({round(rng.uniform(lo, precursor - 10), 4) for _ in range(n)})
    # keep peaks at least 1.2 m/z apart so the truth is resolvable at all
    kept = []
    for m in mz:
        if not kept or m - kept[-1] >= 1.2:
            kept.append(m)
    mz = kept
    inten = [round(rng.choice([rng.uniform(0.02, 0.2), rng.uniform(0.1, 1.0)]), 3) for _ in mz]
    if rng.random() < 0.6:  # the precursor ion survives
        mz.append(precursor)
        inten.append(round(rng.uniform(0.05, 0.9), 3))
    top = int(np.argmax(inten))
    inten = [round(v / inten[top], 3) for v in inten]
    return precursor, np.array(mz), np.array(inten)


def header_for(rng: random.Random, precursor: float):
    """Pick a header dialect; return (text or None, printed fields dict)."""
    pos = rng.random() < 0.7
    sign = "+" if pos else "-"
    ce = rng.choice([10, 20, 25, 30, 35, 40, 45])
    rt = round(rng.uniform(0.5, 15), 2)
    scan = rng.randint(100, 3000)
    style = rng.choice(["d", "d_noce", "esi", "ms2es", "none", "none"])
    f: dict[str, str] = {}
    if style == "d":
        text = f"MS_2024{rng.randint(1000,1231)}_{rng.randint(100,999)}.d: {sign}MS2({precursor:.4f}), {ce:.1f}eV, {rt:.2f}min #{scan}"
        f = {"PEPMASS": f"{precursor:.4f}", "IONMODE": "positive" if pos else "negative", "COLLISION_ENERGY": f"{ce:g}"}
    elif style == "d_noce":
        text = f"JX_2025{rng.randint(1000,1231)}_{rng.randint(100,999)}.d: {sign}MS2({precursor:.4f}), {rt:.2f}min #{scan}"
        f = {"PEPMASS": f"{precursor:.4f}", "IONMODE": "positive" if pos else "negative"}
    elif style == "esi":
        text = f"{sign}ESI Product Ion ({precursor:.4f}) CE {ce}"
        f = {"PEPMASS": f"{precursor:.4f}", "IONMODE": "positive" if pos else "negative", "COLLISION_ENERGY": f"{ce:g}"}
    elif style == "ms2es":
        text = f"MS2 {precursor:.4f} ES{sign}" + (f" CE{ce}" if rng.random() < 0.5 else "")
        f = {"PEPMASS": f"{precursor:.4f}", "IONMODE": "positive" if pos else "negative"}
        if "CE" in text:
            f["COLLISION_ENERGY"] = f"{ce:g}"
    else:
        text = None
    return text, f


def draw_panel(ax, rng, mz, inten, header, formula, letter, style, xlim=None):
    lw = style["lw"]
    ax.vlines(mz, 0, inten * 100, colors=style["color"], linewidth=lw)
    span = mz.max() - mz.min()
    ax.set_xlim(*(xlim or (max(0, mz.min() - 0.08 * span - 10), mz.max() + 0.08 * span + 10)))
    ax.set_ylim(0, 118)
    ax.tick_params(direction=style["tickdir"], labelsize=style["fs"])
    if style["frame"] == "open":
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    ax.set_ylabel(style["ylabel"], fontsize=style["fs"])
    ax.set_xlabel("m/z", fontsize=style["fs"])
    # label the tallest few peaks with 4 decimals
    order = np.argsort(-inten)[: style["nlabels"]]
    for i in order:
        ax.text(mz[i], inten[i] * 100 + 2, f"{mz[i]:.4f}", ha="center", va="bottom",
                rotation=style["labelrot"], fontsize=style["fs"] - 1, color=style["color"])
    if header:
        ax.set_title(header, fontsize=style["fs"], loc=style["titleloc"])
    if formula:
        ax.text(0.01, 0.97, formula, transform=ax.transAxes, va="top", ha="left", fontsize=style["fs"])
    if letter:
        ax.text(0.99, 0.97, letter, transform=ax.transAxes, va="top", ha="right",
                fontsize=style["fs"] + 1, fontweight="bold")


def make_figure(rng: random.Random, stem: str, out: Path):
    n_panels = rng.choices([1, 2, 3], weights=[6, 2, 2])[0]
    style = {
        "font": rng.choice(FONTS),
        "fs": rng.choice([8, 9, 10, 11]),
        "lw": rng.choice([0.8, 1.0, 1.5]),
        "color": rng.choice(["black", "black", "#1f3a93", "#a01010"]),
        "tickdir": rng.choice(["out", "in"]),
        "frame": rng.choice(["box", "open"]),
        "labelrot": rng.choice([0, 0, 90]),
        "nlabels": rng.choice([0, 2, 3, 5]),
        "titleloc": rng.choice(["left", "center"]),
        "ylabel": rng.choice(["Relative abundance (%)", "Intens. [%]", "Intensity"]),
    }
    if BLACK:
        style["color"] = "black"
    plt.rcParams["font.family"] = style["font"]
    w = rng.uniform(5.5, 10)
    h = rng.uniform(2.6, 4.2) * n_panels
    dpi = rng.choice([150, 180, 250, 300])
    shared = n_panels > 1 and not INDEPENDENT_AXES
    fig, axes = plt.subplots(n_panels, 1, figsize=(w, h), dpi=dpi, squeeze=False, sharex=shared)
    truth = []
    specs = [invent_spectrum(rng) for _ in range(n_panels)]
    xlim = None
    if shared:
        lo = min(s[1].min() for s in specs); hi = max(s[1].max() for s in specs)
        xlim = (max(0, lo - 0.08 * (hi - lo) - 10), hi + 0.08 * (hi - lo) + 10)
    for k in range(n_panels):
        precursor, mz, inten = specs[k]
        header, fields = header_for(rng, precursor)
        formula = rng.choice(FORMULAS) if rng.random() < 0.3 else None
        if formula:
            fields["FORMULA"] = formula
        letter = "abc"[k] if n_panels > 1 else None
        draw_panel(axes[k][0], rng, mz, inten, header, formula, letter, style, xlim)
        sid = stem + (letter or "")
        truth.append((sid, fields, mz, inten))
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
    plt.close(fig)
    im = Image.open(buf).convert("RGB")
    tilt = rng.choice([0, 0, 0, 0.2, -0.3, 0.4])
    if tilt:
        im = im.rotate(tilt, resample=Image.BICUBIC, expand=False, fillcolor="white")
    if rng.random() < 0.3:
        im.save(out / f"{stem}.jpg", quality=rng.choice([80, 90]))
        name = f"{stem}.jpg"
    else:
        im.save(out / f"{stem}.png", dpi=(dpi, dpi))
        name = f"{stem}.png"
    meta = dict(style, dpi=dpi, tilt=tilt, file=name, panels=n_panels)
    return truth, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--n", type=int, default=14)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--independent-axes", action="store_true",
                    help="give each stacked panel its own x range")
    ap.add_argument("--black", action="store_true", help="black ink only")
    a = ap.parse_args()
    global INDEPENDENT_AXES, BLACK
    INDEPENDENT_AXES, BLACK = a.independent_axes, a.black
    out = Path(a.out)
    (out / "images").mkdir(parents=True, exist_ok=True)
    rng = random.Random(a.seed)
    lines, styles = [], []
    for i in range(a.n):
        stem = f"h{i + 1:03d}"
        truth, meta = make_figure(rng, stem, out / "images")
        styles.append(meta)
        for sid, fields, mz, inten in truth:
            lines.append("BEGIN IONS")
            lines.append(f"TITLE={sid}")
            for k, v in fields.items():
                lines.append(f"{k}={v}")
            lines += [f"{m:.4f} {v:.3f}" for m, v in zip(mz, inten)]
            lines += ["END IONS", ""]
    (out / "truth.mgf").write_text("\n".join(lines))
    import json
    (out / "styles.json").write_text(json.dumps(styles, indent=1))
    print(f"wrote {a.n} figures, {sum(1 for l in lines if l.startswith('TITLE'))} spectra to {out}")


if __name__ == "__main__":
    main()
