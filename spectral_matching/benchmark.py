"""Local MGF-derived benchmark with structure-disjoint tuning and evaluation."""
from __future__ import annotations

from collections import defaultdict
from contextlib import closing
import csv
from dataclasses import asdict, dataclass
import hashlib
import json
import math
from pathlib import Path
import random
import sqlite3
import sys
from tempfile import TemporaryDirectory
import time
from typing import Callable, Iterable

from .input_loader import ExperimentalSpectrum, PeakList, SimplifiedReference, iter_simplified
from .progressive_search import (
    ExperimentalIndex, Settings, complete_reference_alternatives, refine_spectrum, screen_references,
    structure_key_factory,
)
from .reference_index import ReferenceIndex, ReferenceRecord

TOP_K = (1, 5, 10, 50)
ACCEPTED = {'Strong candidate', 'Preliminary candidate'}


@dataclass(frozen=True)
class Noise:
    missing: float = 0
    weak_floor: float = 0
    log_intensity_sd: float = 0
    extra_fraction: float = 0
    mass_offset: float = 0
    mass_error_sd: float = 0
    detection_limit: int | None = None


PROFILES = {
    'clean': Noise(),
    'mixed': Noise(missing=.20, weak_floor=.05, log_intensity_sd=.35, extra_fraction=.15,
                   mass_offset=.025, mass_error_sd=.012, detection_limit=50),
    'sparse': Noise(missing=.35, weak_floor=.12, log_intensity_sd=.45, extra_fraction=.25,
                    mass_offset=.04, mass_error_sd=.015, detection_limit=2),
}


@dataclass(frozen=True)
class Query:
    spectrum_id: str
    split: str
    mode: str
    profile: str
    structure_key: str
    source_id: str
    source_offset: int
    excluded_offsets: tuple[int, ...]
    peaks: PeakList
    metadata: dict[str, str]
    source_peak_count: int

    def experiment(self) -> ExperimentalSpectrum:
        return ExperimentalSpectrum(self.spectrum_id, self.peaks, self.metadata)


def damage(peaks: PeakList, noise: Noise, rng: random.Random) -> PeakList:
    """Apply detection, measurement and contaminant perturbations to one spectrum."""
    if not peaks:
        raise ValueError('cannot simulate an empty reference spectrum')
    maximum = max(value for _, value in peaks)
    surviving = [(mz, value / maximum) for mz, value in peaks
                 if value / maximum >= noise.weak_floor and rng.random() >= noise.missing]
    if noise.detection_limit is not None:
        surviving = sorted(surviving, key=lambda peak: (-peak[1], peak[0]))[:noise.detection_limit]
    measured = [(mz + noise.mass_offset + rng.gauss(0, noise.mass_error_sd),
                 value * math.exp(rng.gauss(0, noise.log_intensity_sd)))
                for mz, value in surviving]
    if noise.extra_fraction > 0:
        number_extra = math.ceil(noise.extra_fraction * max(1, len(surviving)))
        low, high = min(mz for mz, _ in peaks), max(mz for mz, _ in peaks)
        measured.extend((rng.uniform(low, max(low + .1, high)), rng.uniform(.005, .15))
                        for _ in range(number_extra))
    # A complete detection failure stays empty unless the simulation added noise.
    # Do not impute a true fragment, since that would inflate benchmark accuracy.
    unique: dict[float, float] = {}
    for mz, intensity in measured:
        if math.isfinite(mz) and mz > 0 and math.isfinite(intensity) and intensity > 0:
            unique[mz] = max(intensity, unique.get(mz, 0.))
    measured_max = max(unique.values(), default=1.)
    return tuple((mz, 100 * value / measured_max) for mz, value in sorted(unique.items()))


def _digest(seed: int, text: str) -> bytes:
    return hashlib.sha256(f'{seed}:{text}'.encode()).digest()


def _signature(peaks: PeakList) -> tuple:
    """Treat copies differing only in global intensity scale or order as duplicates."""
    maximum = max(value for _, value in peaks)
    return tuple(sorted((round(mz, 8), round(value / maximum, 8)) for mz, value in peaks))


def build_queries(index: ReferenceIndex, *, seed: int, tuning_molecules: int,
                  evaluation_molecules: int, cross_molecules: int, profiles: Iterable[str],
                  canonicalize: bool | None = None, include_metadata: bool = False,
                  working_dir: Path | None = None) -> tuple[list[Query], dict]:
    """Sample disjoint ground-truth keys, storing group discovery on disk."""
    profiles = tuple(profiles)
    if not profiles or any(name not in PROFILES for name in profiles):
        raise ValueError('unknown or empty noise profile selection')
    if min(tuning_molecules, evaluation_molecules) < 1 or cross_molecules < 0:
        raise ValueError('both splits need at least one exact molecule and a nonnegative cross count')
    key_for, method = structure_key_factory(canonicalize)
    queries: list[Query] = []
    availability = {}
    with TemporaryDirectory(prefix='.benchmark-groups-', dir=working_dir) as directory:
        with closing(sqlite3.connect(Path(directory) / 'groups.sqlite3')) as db:
            db.execute('CREATE TABLE grouping (identity TEXT, bucket INTEGER, priority BLOB, offset INTEGER, info TEXT)')
            def entry(record: ReferenceRecord):
                identity = key_for(record.smiles)
                priority = _digest(seed, identity)
                return identity, priority[0] & 1, priority, record.byte_offset, json.dumps(asdict(record))
            with db:
                db.executemany('INSERT INTO grouping VALUES (?,?,?,?,?)',
                               (entry(record) for record in index.iter_records() if record.smiles and record.peak_count >= 3))
                db.execute('CREATE INDEX grouped_identity ON grouping (identity)')
            for bucket, split, exact_limit in ((0, 'tuning', tuning_molecules), (1, 'evaluation', evaluation_molecules)):
                # Exact and absent cases share base molecules. Cross-record cases
                # have their own count so their cohort need not exclude singletons.
                counts = {'exact': 0, 'different_reference': 0, 'absent': 0}
                grouped = db.execute('SELECT identity, COUNT(*) FROM grouping WHERE bucket=? '
                                     'GROUP BY identity, priority ORDER BY priority', (bucket,))
                for identity, record_count in grouped:
                    if counts['exact'] >= exact_limit and counts['different_reference'] >= cross_molecules:
                        break
                    need_exact = counts['exact'] < exact_limit
                    need_cross = counts['different_reference'] < cross_molecules and record_count > 1
                    if not (need_exact or need_cross):
                        continue
                    group = db.execute('SELECT info FROM grouping WHERE identity=? ORDER BY offset', (identity,))
                    # Choose a deterministic source uniformly by offset hash. No
                    # full spectra are held for an unselected molecule.
                    selected = min((ReferenceRecord(**json.loads(info)) for (info,) in group),
                                   key=lambda record: _digest(seed, f'{identity}:{record.byte_offset}'))
                    peaks = index.get_peaks(selected)
                    signature = _signature(peaks)
                    excluded = []
                    has_other = False
                    if need_cross:
                        for (info,) in db.execute('SELECT info FROM grouping WHERE identity=? ORDER BY offset', (identity,)):
                            other = ReferenceRecord(**json.loads(info))
                            if other.byte_offset == selected.byte_offset or _signature(index.get_peaks(other)) == signature:
                                excluded.append(other.byte_offset)
                            else:
                                has_other = True
                    cases = ('exact', 'absent') if need_exact else ()
                    if has_other:
                        cases += ('different_reference',)
                    for mode in cases:
                        counts[mode] += 1
                        for name in profiles:
                            # Use identical perturbations for the same source
                            # across modes, so the control changes eligibility.
                            rng = random.Random(_digest(seed, f'{split}:{selected.byte_offset}:{name}'))
                            query_id = f'{split}-{len(queries)+1:05d}'
                            queries.append(Query(query_id, split, mode, name, identity, selected.reference_id,
                                                 selected.byte_offset, tuple(excluded) if mode == 'different_reference' else (),
                                                 damage(peaks, PROFILES[name], rng),
                                                 selected.metadata if include_metadata else {}, len(peaks)))
                availability[split] = counts
    if not all(availability[split]['exact'] for split in ('tuning', 'evaluation')):
        raise ValueError('not enough indexed molecular structures for nonempty tuning and evaluation splits')
    tuning = {query.structure_key for query in queries if query.split == 'tuning'}
    evaluation = {query.structure_key for query in queries if query.split == 'evaluation'}
    if tuning & evaluation:
        raise ValueError('benchmark structure-disjoint split failed')
    return queries, {'structure_keys': method, 'molecules_by_mode': availability, 'queries': len(queries),
                     'tuning_structures': len(tuning), 'evaluation_structures': len(evaluation)}


class ScratchCheckpoint:
    """Run one benchmark configuration without writing molecular match reports."""

    def screen_state(self) -> tuple[int, bool, dict]:
        return 0, False, {}

    def save_screen(self, cursor: int, changed: dict, *, finished: bool = False) -> None:
        pass

    def alternatives_cursor(self) -> int:
        return 0

    def save_alternatives(self, cursor: int | None, changed: dict) -> None:
        pass


def restrict_query(query: Query, row: SimplifiedReference, structure_key: str) -> bool:
    """Apply an exclusion before shortlist retention, including alternate records."""
    if structure_key != query.structure_key:
        return True
    if query.mode == 'absent':
        return False
    if query.mode == 'different_reference':
        # The benchmark generates verified offsets for every searchable row.
        return row.byte_offset is not None and row.byte_offset not in query.excluded_offsets
    return True


def peak_rss_mib() -> float | None:
    """Return this process's peak RSS in MiB on platforms that expose it."""
    try:
        import resource
        value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return value / (1024**2 if sys.platform == 'darwin' else 1024)
    except (ImportError, AttributeError):
        return None


def evaluate_queries(index: ReferenceIndex, simplified: Path, queries: Iterable[Query], settings: Settings,
                     *, notify: Callable[[str], None] = lambda _: None) -> tuple[list[dict], dict]:
    """Use the same shortlist and refinement entry points as production matching."""
    started = time.perf_counter()
    queries_by_id = {query.spectrum_id: query for query in queries}
    experiments = {key: query.experiment() for key, query in queries_by_id.items()}
    exp_index = ExperimentalIndex(experiments)
    key_for, _ = structure_key_factory(settings.canonicalize)
    checkpoint = ScratchCheckpoint()
    def eligible(sid: str, row: SimplifiedReference, key: str) -> bool:
        return restrict_query(queries_by_id[sid], row, key)
    shortlists = screen_references(iter_simplified(simplified), exp_index, settings, checkpoint, key_for,
                                   eligible=eligible, progress=notify, interval=10000)
    complete_reference_alternatives(iter_simplified(simplified), exp_index, shortlists, settings, checkpoint,
                                    key_for, eligible=eligible, progress=notify, interval=10000)
    output = []
    stages = [str(size) for size, _ in settings.progression] + ['all']
    for sid, query in queries_by_id.items():
        result = refine_spectrum(experiments[sid], shortlists.get(sid, {}), index, settings)
        candidates = sorted((item for item in result['candidates'] if item['rank'] is not None),
                            key=lambda item: item['rank'])
        if query.mode == 'different_reference' and any(
                alt['byte_offset'] in query.excluded_offsets for item in result['candidates']
                for alt in item['alternatives']):
            raise ValueError('held-out reference leaked into cross-record shortlist')
        retained = {str(event['stage']): set(event['retained_structure_keys'])
                    for event in result['history']}
        rank = next((item['rank'] for item in candidates if item['structure_key'] == query.structure_key), None)
        if query.mode == 'absent' and (rank is not None or any(query.structure_key in keys for keys in retained.values())):
            raise ValueError('absent-control structure leaked into searchable library')
        best = result['best']
        output.append({
            'spectrum_id': sid, 'split': query.split, 'mode': query.mode, 'profile': query.profile,
            'true_structure_key': query.structure_key, 'source_reference_id': query.source_id,
            'source_offset': query.source_offset, 'held_out_records': len(query.excluded_offsets),
            'source_peaks': query.source_peak_count, 'simulated_peaks': len(query.peaks),
            'true_rank': rank, 'final_candidates': len(candidates), 'category': result['category'],
            'accepted': result['category'] in ACCEPTED,
            'predicted_structure_key': best['structure_key'] if best else None,
            'best_score': best['final']['score'] if best else None,
            'matched_peaks': best['final']['matched_peaks'] if best else None,
            'survival': {stage: query.structure_key in retained.get(stage, set()) for stage in stages},
        })
    return output, {'seconds': time.perf_counter() - started, 'peak_process_rss_mib': peak_rss_mib()}


def measure(rows: list[dict]) -> dict:
    """Report candidate recall and acceptance errors with explicit denominators."""
    positives = [row for row in rows if row['mode'] != 'absent']
    negatives = [row for row in rows if row['mode'] == 'absent']
    accepted = [row for row in rows if row['accepted']]
    wrong = sum(row['mode'] == 'absent' or row['true_rank'] != 1 for row in accepted)
    stages = list(rows[0]['survival']) if rows else ()
    def fraction(numerator: int | float, denominator: int) -> float | None:
        return numerator / denominator if denominator else None
    return {
        'queries': len(rows), 'present_queries': len(positives), 'absent_queries': len(negatives),
        **{f'top_{k}_accuracy': fraction(sum(row['true_rank'] is not None and row['true_rank'] <= k
                                           for row in positives), len(positives)) for k in TOP_K},
        'accepted_predictions': len(accepted), 'incorrect_accepted': wrong,
        'false_identification_rate': fraction(wrong, len(accepted)),
        'false_accept_rate_on_absent': fraction(sum(row['accepted'] for row in negatives), len(negatives)),
        'wrong_accept_rate_on_present': fraction(sum(row['accepted'] and row['true_rank'] != 1
                                                     for row in positives), len(positives)),
        'correct_accept_rate_on_present': fraction(sum(row['accepted'] and row['true_rank'] == 1
                                                       for row in positives), len(positives)),
        'max_final_candidates': max((row['final_candidates'] for row in rows), default=0),
        'mean_final_candidates': fraction(sum(row['final_candidates'] for row in rows), len(rows)),
        'stage_survival': {stage: fraction(sum(row['survival'][stage] for row in positives), len(positives))
                           for stage in stages},
    }


def stratified_metrics(rows: list[dict]) -> dict:
    """Preserve exact, held-out reference and absent outcomes separately."""
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in rows:
        groups[row['mode'], row['profile']].append(row)
        groups[row['mode'], 'all'].append(row)
    return {'overall': measure(rows),
            **{f'{mode}:{profile}': measure(values) for (mode, profile), values in sorted(groups.items())}}


def select_by_tuning(records: list[dict], *, max_absent_false_accept: float | None = None) -> dict:
    """Choose by known-structure recall, then by absent-control false accepts."""
    def objective(record: dict) -> tuple:
        metrics = record['metrics']['overall']
        return (-(metrics['top_1_accuracy'] or 0), metrics['false_accept_rate_on_absent'] or 0,
                -(metrics['top_5_accuracy'] or 0), -(metrics['top_10_accuracy'] or 0),
                record['config_id'])
    if not records:
        raise ValueError('no evaluated tuning configurations')
    if max_absent_false_accept is not None:
        records = [trial for trial in records
                   if (rate := trial['metrics']['overall']['false_accept_rate_on_absent']) is not None
                   and rate <= max_absent_false_accept]
        if not records:
            raise ValueError('no tuning configuration meets the requested absent-control false-accept limit')
    return min(records, key=objective)


def write_rows(path: Path, rows: list[dict]) -> None:
    """Write structured results using stable columns and JSON for nested evidence."""
    if not rows:
        return
    with path.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            values = {key: json.dumps(value, separators=(',', ':')) if isinstance(value, (dict, list, tuple)) else value
                      for key, value in row.items()}
            for key, value in values.items():
                if isinstance(value, str) and value.lstrip().startswith(('=', '+', '-', '@')):
                    values[key] = "'" + value
            writer.writerow(values)
    path.chmod(0o600)
