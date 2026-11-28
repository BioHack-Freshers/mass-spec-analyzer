"""Reusable SQLite index of full reference MGF blocks by binary byte offset."""
from __future__ import annotations

import csv
import hashlib
import heapq
import json
import math
import os
import sqlite3
import tempfile
from collections import OrderedDict
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterator

from .input_loader import Peak, PeakList, SimplifiedReference

VERSION = '1'
LINE_LIMIT = 1 << 20
PEAK_CACHE_LIMIT = 100_000
IDENTIFIERS = ('REFERENCE_ID', 'REFERENCEID', 'SPECTRUM_ID', 'SPECTRUMID', 'ID', 'TITLE', 'SCANS')
METADATA = set(IDENTIFIERS) | {
    'SMILES', 'INCHIKEY', 'PEPMASS', 'PRECURSOR_MZ', 'PRECURSORMZ', 'IONMODE',
    'POLARITY', 'CHARGE', 'ADDUCT', 'COLLISION_ENERGY', 'COLLISION_ENERGY_1', 'COLLISIONENERGY',
}


class ReferenceChangedError(ValueError):
    """The indexed MGF changed while a run was using it."""


@dataclass(frozen=True)
class ReferenceRecord:
    reference_id: str
    byte_offset: int
    block_length: int
    smiles: str
    inchikey: str | None
    precursor_mz: float | None
    polarity: str | None
    charge: str | None
    adduct: str | None
    collision_energy: str | None
    peak_count: int

    @property
    def metadata(self) -> dict[str, str]:
        fields = ('precursor_mz', 'polarity', 'charge', 'adduct', 'collision_energy')
        return {key: str(value) for key in fields if (value := getattr(self, key)) is not None}


def _stamp(path: Path) -> tuple[int, ...]:
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def source_fingerprint(path: Path) -> str:
    """Hash a file without loading its complete contents into memory."""
    path = Path(path)
    before = _stamp(path)
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if _stamp(path) != before:
        raise ValueError(f'input changed while it was read: {path}')
    return digest


def strongest_peaks(peaks: PeakList, count: int) -> PeakList:
    """Return the strongest peaks, resolving exact intensity ties by higher m/z."""
    return tuple((mz, intensity) for intensity, mz in
                 heapq.nlargest(count, ((intensity, mz) for mz, intensity in peaks)))


def _normalised_top3(peaks: PeakList) -> PeakList:
    top = strongest_peaks(peaks, 3)
    if len(top) != 3 or top[0][1] <= 0:
        raise ValueError('three peaks and a positive maximum are required for a reference fingerprint')
    maximum = top[0][1]
    return tuple((float(mass), round(intensity / maximum * 100.0, 4)) for mass, intensity in top)


def _signature(peaks: PeakList, mass_decimals: int | None = None) -> str:
    canonical = ((round(mz, mass_decimals) if mass_decimals is not None else mz, intensity)
                 for mz, intensity in _normalised_top3(peaks))
    # Sorting by mass after normalization makes the fingerprint independent
    # of the order of input columns when intensities round to a tie.
    return json.dumps(sorted(canonical), separators=(',', ':'), allow_nan=False)


def _line_value(content: bytes, metadata: dict[str, str]) -> Peak | None:
    if b'=' in content:
        key, _, raw = content.partition(b'=')
        name = key.strip().decode('ascii', errors='replace').upper()
        if name in METADATA:
            metadata[name] = raw.decode('utf-8', errors='replace').strip()
        return None
    parts = content.split(None, 2)
    if len(parts) < 2:
        return None
    try:
        mass, intensity = float(parts[0]), float(parts[1])
    except (ValueError, OverflowError):
        return None
    if math.isfinite(mass) and math.isfinite(intensity) and mass > 0 and intensity > 0:
        return mass, intensity
    return None


def _precursor(metadata: dict[str, str]) -> float | None:
    for name in ('PRECURSOR_MZ', 'PRECURSORMZ', 'PEPMASS'):
        try:
            value = float(metadata.get(name, '').split()[0])
        except (ValueError, IndexError):
            continue
        if math.isfinite(value) and value > 0:
            return value
    return None


_FIELDS = ('reference_id, byte_offset, block_length, smiles, inchikey, precursor_mz, '
           'polarity, charge, adduct, collision_energy, peak_count')


class ReferenceIndex:
    """Link simplified reference fingerprints to all compatible full MGF records.

    Index creation streams the source once and stores metadata and three-peak
    signatures rather than copying full spectra. Reopening a prior index checks
    the source SHA-256. Random access reads a single record at a time.
    """

    def __init__(self, mgf_path: Path, sqlite_path: Path, cache_size: int = 64, *,
                 progress: Callable[[int], None] | None = None):
        self.mgf_path = Path(mgf_path).resolve()
        self.sqlite_path = Path(sqlite_path).resolve()
        if self.mgf_path == self.sqlite_path or (self.sqlite_path.exists()
                                                and self.sqlite_path.samefile(self.mgf_path)):
            raise ValueError('reference index and MGF must be different files')
        if self.mgf_path.suffix.lower() != '.mgf':
            raise ValueError('full reference library must be an MGF file')
        if cache_size < 0:
            raise ValueError('cache size must be nonnegative')
        self._cache_size = cache_size
        self._cache: OrderedDict[int, PeakList] = OrderedDict()
        self._cached_peaks = 0
        self._source_stamp = _stamp(self.mgf_path)

        # Never replace any existing file that this program does not recognize
        # as its own index. A stale recognized index is atomically rebuilt.
        metadata = self._previous_metadata()
        self.reused = False
        if metadata is not None and metadata.get('version') == VERSION:
            self.source_sha256 = source_fingerprint(self.mgf_path)
            if metadata.get('source_sha256') == self.source_sha256:
                self.reused = True
        if not self.reused:
            self.source_sha256 = self._build(progress)
        self._check_source()
        self._db = self._connect()
        try:
            self._stream = self.mgf_path.open('rb')
        except BaseException:
            self._db.close()
            raise

    def _connect(self) -> sqlite3.Connection:
        return sqlite3.connect(self.sqlite_path.as_uri() + '?mode=ro', uri=True)

    def _previous_metadata(self) -> dict[str, str] | None:
        if not self.sqlite_path.exists():
            return None
        try:
            with closing(self._connect()) as db:
                metadata = dict(db.execute('SELECT key, value FROM source_metadata'))
        except sqlite3.Error as exc:
            raise ValueError(f'index path is already occupied by an unrecognized file: {self.sqlite_path}') from exc
        if metadata.get('format') != 'progressive-spectral-matching':
            raise ValueError(f'index path is already occupied by an unrecognized file: {self.sqlite_path}')
        return metadata

    def _check_source(self) -> None:
        try:
            current = _stamp(self.mgf_path)
        except OSError as error:
            raise ReferenceChangedError(f'indexed MGF is no longer available: {self.mgf_path}') from error
        if current != self._source_stamp:
            raise ReferenceChangedError(f'MGF changed after its index was opened: {self.mgf_path}')

    def _build(self, progress: Callable[[int], None] | None) -> str:
        self.sqlite_path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        fd, name = tempfile.mkstemp(prefix='.reference-index-', dir=self.sqlite_path.parent)
        os.close(fd)
        temporary = Path(name)
        db = sqlite3.connect(temporary)
        try:
            db.executescript('''
                PRAGMA journal_mode = OFF;
                CREATE TABLE source_metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
                CREATE TABLE records (
                    reference_id TEXT NOT NULL, byte_offset INTEGER PRIMARY KEY,
                    block_length INTEGER NOT NULL, smiles TEXT NOT NULL, inchikey TEXT,
                    precursor_mz REAL, polarity TEXT, charge TEXT, adduct TEXT,
                    collision_energy TEXT, peak_count INTEGER NOT NULL,
                    signature TEXT, top_three TEXT
                );
                CREATE TABLE aliases (alias TEXT NOT NULL, byte_offset INTEGER NOT NULL,
                    PRIMARY KEY (alias, byte_offset)) WITHOUT ROWID;
            ''')
            digest = hashlib.sha256()
            count = self._scan(db, digest.update, progress)
            if count == 0:
                raise ValueError('MGF contains no complete reference spectra')
            self._check_source()
            db.executescript('CREATE INDEX record_signatures ON records (smiles, signature);')
            sha = digest.hexdigest()
            db.executemany('INSERT INTO source_metadata VALUES (?, ?)', (
                ('format', 'progressive-spectral-matching'), ('version', VERSION),
                ('source_sha256', sha), ('record_count', str(count)),
            ))
            db.commit()
            db.close()
            os.replace(temporary, self.sqlite_path)
            return sha
        finally:
            db.close()
            temporary.unlink(missing_ok=True)

    def _scan(self, db: sqlite3.Connection, digest_update: Callable[[bytes], None],
              progress: Callable[[int], None] | None) -> int:
        offset = count = 0
        block_start: int | None = None
        peak_count = 0
        heap: list[tuple[float, float]] = []
        metadata: dict[str, str] = {}
        with self.mgf_path.open('rb') as stream:
            while line := stream.readline(LINE_LIMIT + 1):
                if len(line) > LINE_LIMIT:
                    raise ValueError(f'MGF line exceeds {LINE_LIMIT} bytes at offset {offset}')
                digest_update(line)
                content = line.strip()
                if offset == 0:
                    content = content.removeprefix(b'\xef\xbb\xbf')
                marker = content.upper()
                next_offset = offset + len(line)
                if marker == b'BEGIN IONS':
                    if block_start is not None:
                        raise ValueError(f'nested MGF block at offset {offset}')
                    block_start = offset
                    peak_count, heap, metadata = 0, [], {}
                elif marker == b'END IONS' and block_start is not None:
                    aliases = {metadata[key] for key in IDENTIFIERS if metadata.get(key)}
                    identifier = next((metadata[key] for key in IDENTIFIERS if metadata.get(key)),
                                      f'offset:{block_start}')
                    aliases.add(identifier)
                    top = tuple((mz, intensity) for intensity, mz in heap)
                    signature = _signature(top) if len(top) == 3 else None
                    record = (identifier, block_start, next_offset - block_start,
                              metadata.get('SMILES', ''), metadata.get('INCHIKEY', '').upper() or None,
                              _precursor(metadata), metadata.get('IONMODE') or metadata.get('POLARITY'),
                              metadata.get('CHARGE'), metadata.get('ADDUCT'),
                              metadata.get('COLLISION_ENERGY') or metadata.get('COLLISION_ENERGY_1')
                              or metadata.get('COLLISIONENERGY'), peak_count, signature,
                              json.dumps(_normalised_top3(top)) if signature is not None else None)
                    db.execute('INSERT INTO records VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)', record)
                    db.executemany('INSERT INTO aliases VALUES (?,?)', ((alias, block_start) for alias in aliases))
                    block_start = None
                    count += 1
                    if progress is not None and count % 5000 == 0:
                        progress(count)
                elif block_start is not None:
                    peak = _line_value(content, metadata)
                    if peak is not None:
                        mz, intensity = peak
                        peak_count += 1
                        if len(heap) < 3:
                            heapq.heappush(heap, (intensity, mz))
                        elif (intensity, mz) > heap[0]:
                            heapq.heapreplace(heap, (intensity, mz))
                offset = next_offset
        if block_start is not None:
            raise ValueError(f'unterminated MGF spectrum at offset {block_start}')
        return count

    def __enter__(self) -> ReferenceIndex:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def close(self) -> None:
        self._stream.close()
        self._db.close()
        self._cache.clear()
        self._cached_peaks = 0

    def iter_records(self) -> Iterator[ReferenceRecord]:
        """Stream metadata for all indexed MGF blocks, in source order."""
        self._check_source()
        for row in self._db.execute(f'SELECT {_FIELDS} FROM records ORDER BY byte_offset'):
            yield ReferenceRecord(*row)

    def associate(self, simplified: SimplifiedReference, *,
                  mass_decimals: int | None = None) -> tuple[ReferenceRecord, ...]:
        """Return every verified compatible record, possibly none.

        Explicit identifier and offset are filters and must still agree with
        SMILES and the top-three signature. The default matches exact masses.
        An explicit `mass_decimals` accommodates deliberately rounded inputs
        while retaining all alternatives compatible at the declared precision.
        """
        self._check_source()
        if mass_decimals is not None and not 0 <= mass_decimals <= 12:
            raise ValueError('mass precision must be between 0 and 12 decimal places')
        where = ['smiles = ?']
        values: list[int | str] = [simplified.smiles]
        signature = _signature(simplified.peaks, mass_decimals)
        if mass_decimals is None:
            where.append('signature = ?')
            values.append(signature)
        else:
            where.append('top_three IS NOT NULL')
        if simplified.byte_offset is not None:
            where.append('byte_offset = ?')
            values.append(simplified.byte_offset)
        if simplified.reference_id is not None:
            where.append('byte_offset IN (SELECT byte_offset FROM aliases WHERE alias = ?)')
            values.append(simplified.reference_id)
        if simplified.inchikey is not None:
            where.append('inchikey = ?')
            values.append(simplified.inchikey)
        records = self._db.execute(f'SELECT {_FIELDS}, top_three FROM records WHERE '
                                   + ' AND '.join(where) + ' ORDER BY byte_offset', values)
        return tuple(ReferenceRecord(*row[:-1]) for row in records
                     if mass_decimals is None or _signature(tuple(json.loads(row[-1])), mass_decimals) == signature)

    def get_peaks(self, record: ReferenceRecord) -> PeakList:
        """Read a single original MGF block, with a bounded recent-record cache."""
        self._check_source()
        offset = record.byte_offset
        if offset in self._cache:
            self._cache.move_to_end(offset)
            return self._cache[offset]
        self._stream.seek(offset)
        end = offset + record.block_length
        first = self._stream.readline(LINE_LIMIT + 1).strip().removeprefix(b'\xef\xbb\xbf').upper()
        if first != b'BEGIN IONS':
            raise ValueError(f'MGF reference offset {offset} does not point to a spectrum')
        collected: list[Peak] = []
        metadata: dict[str, str] = {}
        found_end = False
        while self._stream.tell() < end:
            line = self._stream.readline(LINE_LIMIT + 1)
            if not line or len(line) > LINE_LIMIT or self._stream.tell() > end:
                break
            content = line.strip()
            if content.upper() == b'END IONS':
                found_end = self._stream.tell() == end
                break
            peak = _line_value(content, metadata)
            if peak is not None:
                collected.append(peak)
        self._check_source()
        if not found_end or metadata.get('SMILES', '') != record.smiles or len(collected) != record.peak_count:
            raise ValueError(f'MGF record at offset {offset} no longer matches its index')
        peaks = tuple(collected)
        if self._cache_size and len(peaks) <= PEAK_CACHE_LIMIT:
            while (len(self._cache) >= self._cache_size
                   or self._cached_peaks + len(peaks) > PEAK_CACHE_LIMIT):
                _, removed = self._cache.popitem(last=False)
                self._cached_peaks -= len(removed)
            self._cache[offset] = peaks
            self._cached_peaks += len(peaks)
        return peaks

    def write_simplified(self, path: Path) -> int:
        """Write a new compressor-compatible CSV with reference IDs and offsets."""
        destination = Path(path)
        self._check_source()
        destination.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        fd = os.open(destination, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
        count = 0
        try:
            with os.fdopen(fd, 'w', encoding='utf-8', newline='') as stream:
                writer = csv.writer(stream)
                writer.writerow(['SMILES', 'mz_1', 'intensity_1', 'mz_2', 'intensity_2',
                                 'mz_3', 'intensity_3', 'reference_id', 'byte_offset', 'inchikey'])
                records = self._db.execute('SELECT smiles, top_three, reference_id, byte_offset, inchikey '
                                           "FROM records WHERE smiles != '' AND top_three IS NOT NULL "
                                           'ORDER BY byte_offset')
                for smiles, encoded, identifier, offset, inchikey in records:
                    fields = [value for peak in json.loads(encoded) for value in peak]
                    writer.writerow([smiles, *fields, identifier, offset, inchikey])
                    count += 1
        except BaseException:
            destination.unlink(missing_ok=True)
            raise
        return count
