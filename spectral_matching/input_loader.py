"""Read validated CSV or XLSX inputs for progressive spectrum matching."""
from __future__ import annotations

import csv
import math
import re
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

Peak = tuple[float, float]
PeakList = tuple[Peak, ...]


@dataclass(frozen=True)
class ExperimentalSpectrum:
    spectrum_id: str
    peaks: PeakList
    metadata: dict[str, str]


@dataclass(frozen=True)
class SimplifiedReference:
    row_index: int
    smiles: str
    peaks: PeakList
    reference_id: str | None = None
    byte_offset: int | None = None
    inchikey: str | None = None


@dataclass(frozen=True)
class _Cell:
    value: object
    number_format: str = ''


def _header(value: object) -> str:
    return str(value or '').strip().casefold().replace('-', '_').replace(' ', '_')


@contextmanager
def _table(path: Path, required: set[str]) -> Iterator[Iterator[tuple[int, dict[str, _Cell]]]]:
    """Yield numbered rows from CSV or the first worksheet of an XLSX."""
    def numbered(rows: Iterator[tuple[_Cell, ...]]) -> Iterator[tuple[int, dict[str, _Cell]]]:
        title = next(rows, ())
        headers = [_header(cell.value) for cell in title]
        names = [name for name in headers if name]
        if len(names) != len(set(names)):
            raise ValueError(f'{path.name}: duplicate column names')
        missing = required.difference(names)
        if missing:
            raise ValueError(f'{path.name}: missing required columns {", ".join(sorted(missing))}')
        for number, row in enumerate(rows, 2):
            if not any(cell.value is not None and str(cell.value).strip() for cell in row):
                continue
            if any(cell.value is not None and str(cell.value).strip() for cell in row[len(headers):]):
                raise ValueError(f'{path.name} row {number}: values outside named columns')
            yield number, {key: row[i] if i < len(row) else _Cell(None)
                           for i, key in enumerate(headers) if key}

    extension = path.suffix.lower()
    if extension == '.csv':
        with path.open(encoding='utf-8-sig', newline='') as stream:
            yield numbered(tuple(_Cell(value) for value in row) for row in csv.reader(stream, strict=True))
    elif extension == '.xlsx':
        try:
            from openpyxl import load_workbook
        except ImportError as exc:
            raise ValueError('XLSX inputs require openpyxl') from exc
        workbook = load_workbook(path, read_only=True, data_only=True)
        try:
            yield numbered(tuple(_Cell(cell.value, cell.number_format or '') for cell in row)
                           for row in workbook.worksheets[0].iter_rows())
        finally:
            workbook.close()
    else:
        raise ValueError(f'{path.name}: expected a CSV or XLSX input')


def _text(value: object) -> str:
    return str(value).strip() if value is not None else ''


def _identifier(cell: _Cell, source: str) -> str:
    value = cell.value
    if isinstance(value, str):
        identifier = value.strip()
    elif (isinstance(value, (int, float)) and not isinstance(value, bool)
          and math.isfinite(value) and value >= 0 and int(value) == value
          and re.fullmatch('0{2,}', cell.number_format)):
        identifier = str(int(value)).zfill(len(cell.number_format))
    else:
        raise ValueError(f'{source}: Spectrum ID must be text or a zero-padded XLSX integer')
    if not identifier or any(not char.isprintable() for char in identifier):
        raise ValueError(f'{source}: invalid Spectrum ID')
    return identifier


def _number(value: object, name: str, where: str, *, strictly_positive: bool) -> float:
    try:
        if isinstance(value, bool):
            raise ValueError
        number = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f'{where}: invalid {name}') from exc
    if not math.isfinite(number) or number < 0 or (strictly_positive and number == 0):
        raise ValueError(f'{where}: invalid {name}')
    return number


METADATA_ALIASES = {
    'precursor_mz': ('precursor_m/z', 'precursor_mz', 'precursormz', 'pepmass'),
    'polarity': ('polarity', 'ionisation_polarity', 'ionization_polarity', 'ionmode', 'ion_mode'),
    'charge': ('charge',),
    'adduct': ('adduct',),
    'collision_energy': ('collision_energy', 'collisionenergy', 'collision_energy_1'),
    'extraction_quality': ('extraction_quality', 'quality'),
}


def load_experimental(path: Path) -> dict[str, ExperimentalSpectrum]:
    """Group numerical peaks by exact ID and retain optional metadata columns.

    Each mass must be distinct within its spectrum. This prevents duplicate
    spreadsheet rows from being counted as additional independent peaks.
    """
    path = Path(path)
    peaks: dict[str, list[Peak]] = {}
    masses: dict[str, set[float]] = {}
    metadata: dict[str, dict[str, str]] = {}
    required = {'spectrum_id', 'm/z', 'relative_intensity'}
    with _table(path, required) as rows:
        for number, row in rows:
            source = f'{path.name} row {number}'
            identifier = _identifier(row['spectrum_id'], source)
            mz = _number(row['m/z'].value, 'm/z', source, strictly_positive=True)
            intensity = _number(row['relative_intensity'].value, 'relative intensity', source,
                                strictly_positive=False)
            if mz in masses.setdefault(identifier, set()):
                raise ValueError(f'{source}: duplicate m/z in spectrum {identifier!r}')
            masses[identifier].add(mz)
            peaks.setdefault(identifier, []).append((mz, intensity))
            spectrum_metadata = metadata.setdefault(identifier, {})
            for key, aliases in METADATA_ALIASES.items():
                for alias in aliases:
                    value = _text(row.get(alias, _Cell(None)).value)
                    if value:
                        if key == 'precursor_mz':
                            value = str(_number(value.split()[0], 'precursor m/z', source,
                                                strictly_positive=True))
                        prior = spectrum_metadata.setdefault(key, value)
                        if prior != value:
                            raise ValueError(f'{source}: conflicting {key} in spectrum {identifier!r}')
    if not peaks:
        raise ValueError(f'{path.name}: no experimental peaks')
    return {identifier: ExperimentalSpectrum(identifier, tuple(sorted(values)), metadata[identifier])
            for identifier, values in peaks.items()}


def iter_simplified(path: Path) -> Iterator[SimplifiedReference]:
    """Stream reference fingerprints, with zero-based indices over data rows."""
    path = Path(path)
    required = {'smiles', *(f'{field}_{n}' for field in ('mz', 'intensity') for n in (1, 2, 3))}
    with _table(path, required) as rows:
        for row_index, (number, row) in enumerate(rows):
            source = f'{path.name} row {number}'
            smiles = _text(row['smiles'].value)
            if not smiles:
                raise ValueError(f'{source}: missing SMILES')
            peaks = tuple((_number(row[f'mz_{n}'].value, 'reference m/z', source, strictly_positive=True),
                           _number(row[f'intensity_{n}'].value, 'reference intensity', source,
                                   strictly_positive=False)) for n in (1, 2, 3))
            if not any(intensity > 0 for _, intensity in peaks):
                raise ValueError(f'{source}: all reference intensities are zero')
            offset_cell = row.get('byte_offset', _Cell(None)).value
            offset_text = _text(offset_cell)
            if isinstance(offset_cell, float) and math.isfinite(offset_cell) and offset_cell.is_integer():
                offset_text = str(int(offset_cell))
            if offset_text and not re.fullmatch(r'[0-9]+', offset_text):
                raise ValueError(f'{source}: byte_offset must be a nonnegative integer')
            offset = int(offset_text) if offset_text else None
            if offset is not None and offset > (1 << 63) - 1:
                raise ValueError(f'{source}: byte_offset is too large')
            reference_id = _text(row.get('reference_id', _Cell(None)).value)
            inchikey = _text(row.get('inchikey', _Cell(None)).value)
            yield SimplifiedReference(row_index, smiles, peaks, reference_id or None, offset,
                                      inchikey.upper() if inchikey else None)
