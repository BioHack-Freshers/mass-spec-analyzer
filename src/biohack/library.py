"""The reference spectral library, flattened for fast search.

150k spectra is too many to compare one at a time, so we store every peak
of every spectrum in one array sorted by m/z. A query peak then becomes a
pair of `searchsorted` calls, and scoring is one scatter-add over the
spectra it touched.

The flattened form is cached under `cache/`, which is git-ignored, so the
first run pays the parse and later runs start in a second.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .spectra import read_mgf

CACHE_DIR = Path("cache")


@dataclass
class Library:
    peak_mz: np.ndarray  # (P,) float32, sorted
    peak_intensity: np.ndarray  # (P,) float32
    peak_owner: np.ndarray  # (P,) int32 index into the spectrum tables
    offsets: np.ndarray  # (N+1,) int64, into the per-spectrum peak block
    block_mz: np.ndarray  # (P,) float32, peaks grouped by spectrum
    block_intensity: np.ndarray
    precursor: np.ndarray  # (N,) float32, nan where unknown
    positive: np.ndarray  # (N,) bool
    smiles: list[str]
    inchikey: list[str]
    formula: list[str]
    name: list[str]
    adduct: list[str]
    title: list[str]
    _formula_index: dict | None = None

    def __len__(self) -> int:
        return len(self.smiles)

    def by_formula(self, formula: str) -> np.ndarray:
        """Indices of every library entry with this molecular formula."""
        if self._formula_index is None:
            index: dict[str, list[int]] = {}
            for i, f in enumerate(self.formula):
                if f:
                    index.setdefault(f, []).append(i)
            self._formula_index = {k: np.array(v) for k, v in index.items()}
        return self._formula_index.get(formula, np.zeros(0, dtype=int))

    def peaks(self, i: int) -> tuple[np.ndarray, np.ndarray]:
        a, b = self.offsets[i], self.offsets[i + 1]
        return self.block_mz[a:b], self.block_intensity[a:b]


def _formula_from_inchi(inchi: str) -> str:
    """The molecular formula is the first layer of an InChI string, so the
    library already tells us every structure's formula for free."""
    if not inchi.startswith("InChI="):
        return ""
    parts = inchi.split("/")
    return parts[1] if len(parts) > 1 else ""


def _cache_paths(source: Path) -> tuple[Path, Path]:
    key = f"{source.stem}-{source.stat().st_size}"
    return CACHE_DIR / f"{key}.npz", CACHE_DIR / f"{key}.json"


def build(source: str | Path, use_cache: bool = True) -> Library:
    source = Path(source)
    npz_path, json_path = _cache_paths(source)
    if use_cache and npz_path.exists() and json_path.exists():
        arrays = np.load(npz_path)
        meta = json.loads(json_path.read_text())
        return Library(
            peak_mz=arrays["peak_mz"],
            peak_intensity=arrays["peak_intensity"],
            peak_owner=arrays["peak_owner"],
            offsets=arrays["offsets"],
            block_mz=arrays["block_mz"],
            block_intensity=arrays["block_intensity"],
            precursor=arrays["precursor"],
            positive=arrays["positive"],
            **meta,
        )

    mzs: list[np.ndarray] = []
    ins: list[np.ndarray] = []
    precursor: list[float] = []
    positive: list[bool] = []
    smiles: list[str] = []
    inchikey: list[str] = []
    formula: list[str] = []
    name: list[str] = []
    adduct: list[str] = []
    title: list[str] = []

    for s in read_mgf(source):
        order = np.argsort(s.mz)
        mz = s.mz[order].astype(np.float32)
        inten = s.intensity[order].astype(np.float32)
        top = inten.max() if len(inten) else 0.0
        if top:
            inten = inten / top
        mzs.append(mz)
        ins.append(inten)
        try:
            precursor.append(float(s.meta.get("PRECURSOR_MZ", s.meta.get("PEPMASS", "nan"))))
        except ValueError:
            precursor.append(float("nan"))
        positive.append(str(s.meta.get("IONMODE", "")).lower().startswith("pos"))
        smiles.append(s.meta.get("SMILES", ""))
        inchikey.append(s.meta.get("INCHIKEY", ""))
        formula.append(_formula_from_inchi(s.meta.get("INCHI", "")))
        name.append(s.meta.get("COMPOUND_NAME", ""))
        adduct.append(s.meta.get("ADDUCT", ""))
        title.append(s.title)

    counts = np.array([len(m) for m in mzs], dtype=np.int64)
    offsets = np.concatenate([[0], np.cumsum(counts)])
    block_mz = np.concatenate(mzs) if mzs else np.zeros(0, dtype=np.float32)
    block_intensity = np.concatenate(ins) if ins else np.zeros(0, dtype=np.float32)
    owner = np.repeat(np.arange(len(mzs), dtype=np.int32), counts)

    order = np.argsort(block_mz, kind="stable")
    lib = Library(
        peak_mz=block_mz[order],
        peak_intensity=block_intensity[order],
        peak_owner=owner[order],
        offsets=offsets,
        block_mz=block_mz,
        block_intensity=block_intensity,
        precursor=np.array(precursor, dtype=np.float32),
        positive=np.array(positive, dtype=bool),
        smiles=smiles,
        inchikey=inchikey,
        formula=formula,
        name=name,
        adduct=adduct,
        title=title,
    )

    if use_cache:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            npz_path,
            peak_mz=lib.peak_mz,
            peak_intensity=lib.peak_intensity,
            peak_owner=lib.peak_owner,
            offsets=lib.offsets,
            block_mz=lib.block_mz,
            block_intensity=lib.block_intensity,
            precursor=lib.precursor,
            positive=lib.positive,
        )
        json_path.write_text(
            json.dumps(
                {
                    "smiles": smiles,
                    "inchikey": inchikey,
                    "formula": formula,
                    "name": name,
                    "adduct": adduct,
                    "title": title,
                }
            )
        )
    return lib
