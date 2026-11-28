"""One image in, one or more spectra out.

This is the whole of part one of the challenge. Everything it needs it
reads off the picture: the plot furniture, the axis calibration, the stems
and the printed text.
"""

from __future__ import annotations

import string
from pathlib import Path

import numpy as np

from . import axes, layout, metadata, peaks, raster
from .spectra import Spectrum

LETTERS = string.ascii_lowercase


def spectrum_ids(stem: str, n_panels: int) -> list[str]:
    """`0578.png` is spectrum 0578; a three-panel figure is 0578a..0578c,
    counting from the top panel down."""
    if n_panels <= 1:
        return [stem]
    return [f"{stem}{LETTERS[i]}" for i in range(n_panels)]


def _meta_dict(h: metadata.Header) -> dict[str, str]:
    out: dict[str, str] = {}
    if h.precursor_mz is not None:
        out["PEPMASS"] = f"{h.precursor_mz:.4f}"
    if h.polarity:
        out["IONMODE"] = h.polarity
        out["CHARGE"] = "1+" if h.polarity == "positive" else "1-"
    if h.ms_level is not None:
        out["MSLEVEL"] = str(h.ms_level)
    if h.collision_energy is not None:
        out["COLLISION_ENERGY"] = f"{h.collision_energy:g}"
    if h.formula:
        out["FORMULA"] = h.formula
    if h.ionisation:
        out["IONISATION"] = h.ionisation
    if h.retention_time is not None:
        out["RTINMINUTES"] = f"{h.retention_time:g}"
    if h.scan:
        out["SCANS"] = h.scan
    if h.source_file:
        out["SOURCE_FILE"] = h.source_file
    return out


def extract_image(path: str | Path, read_metadata: bool = True) -> list[Spectrum]:
    path = Path(path)
    r = raster.deskew(raster.load(path))
    L = layout.analyse(r)
    axis = axes.calibrate_x(r, L)
    ids = spectrum_ids(path.stem, len(L.panels))

    out: list[Spectrum] = []
    for sid, panel in zip(ids, L.panels):
        if axis is None:
            out.append(Spectrum(title=sid, mz=np.array([]), intensity=np.array([]), meta={}))
            continue
        pk, _refined, residuals = peaks.extract_peaks(r, panel, axis)
        meta = _meta_dict(metadata.read(r, panel)) if read_metadata else {}
        out.append(
            Spectrum(
                title=sid,
                mz=np.array([p.mz for p in pk]),
                intensity=np.array([p.intensity for p in pk]),
                meta=meta,
                diagnostics={
                    "n_labelled": sum(1 for p in pk if p.labelled),
                    "calibration_residuals": [round(v, 4) for v in residuals],
                },
            )
        )
    return out
