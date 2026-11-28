"""The spectrum record and MGF reading/writing."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

import numpy as np


@dataclass
class Spectrum:
    title: str
    mz: np.ndarray
    intensity: np.ndarray
    meta: dict[str, str] = field(default_factory=dict)
    # Measurements about how this spectrum was read. Deliberately NOT part
    # of `meta`, because the brief scores the header on fields the picture
    # actually printed, and these were not printed on anything.
    diagnostics: dict = field(default_factory=dict)

    @property
    def precursor(self) -> float | None:
        v = self.meta.get("PEPMASS")
        try:
            return float(str(v).split()[0]) if v is not None else None
        except ValueError:
            return None

    @property
    def polarity(self) -> str | None:
        v = self.meta.get("IONMODE")
        return v.lower() if v else None

    def normalised(self) -> "Spectrum":
        if len(self.intensity) == 0:
            return self
        top = self.intensity.max()
        inten = self.intensity / top if top else self.intensity
        return Spectrum(self.title, self.mz, inten, dict(self.meta))


MGF_ORDER = [
    "PEPMASS",
    "CHARGE",
    "IONMODE",
    "MSLEVEL",
    "ADDUCT",
    "COLLISION_ENERGY",
    "FORMULA",
    "IONISATION",
    "RTINMINUTES",
    "SCANS",
    "SOURCE_FILE",
]


def write_mgf(path: str | Path, spectra: Iterable[Spectrum]) -> int:
    n = 0
    with open(path, "w") as fh:
        for s in spectra:
            fh.write("BEGIN IONS\n")
            fh.write(f"TITLE={s.title}\n")
            for key in MGF_ORDER:
                if key in s.meta and s.meta[key] not in (None, ""):
                    fh.write(f"{key}={s.meta[key]}\n")
            for key in sorted(set(s.meta) - set(MGF_ORDER) - {"TITLE"}):
                fh.write(f"{key}={s.meta[key]}\n")
            for mz, inten in zip(s.mz, s.intensity):
                fh.write(f"{mz:.4f} {inten:.4f}\n")
            fh.write("END IONS\n\n")
            n += 1
    return n


_PAIR = re.compile(r"^\s*([0-9.eE+-]+)[\s,]+([0-9.eE+-]+)\s*$")


def read_mgf(path: str | Path) -> Iterator[Spectrum]:
    """Stream an MGF file. The reference library is 150k spectra, so this
    never builds the whole thing in memory at once."""
    title = ""
    meta: dict[str, str] = {}
    mzs: list[float] = []
    ins: list[float] = []
    inside = False
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line == "BEGIN IONS":
                inside, title, meta, mzs, ins = True, "", {}, [], []
                continue
            if line == "END IONS":
                if inside:
                    yield Spectrum(
                        title=title or meta.get("TITLE", ""),
                        mz=np.array(mzs, dtype=float),
                        intensity=np.array(ins, dtype=float),
                        meta=meta,
                    )
                inside = False
                continue
            if not inside:
                continue
            m = _PAIR.match(line)
            if m and "=" not in line:
                try:
                    mzs.append(float(m.group(1)))
                    ins.append(float(m.group(2)))
                except ValueError:
                    pass
                continue
            if "=" in line:
                key, _, value = line.partition("=")
                key = key.strip().upper()
                if key == "TITLE":
                    title = value.strip()
                meta[key] = value.strip()
