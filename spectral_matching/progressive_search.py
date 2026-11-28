"""Stream fingerprints once, then refine and verify shortlisted structures."""
from __future__ import annotations

import bisect
from dataclasses import dataclass, asdict
from functools import lru_cache
import math
import re
import time
from typing import Callable, Iterable

from .input_loader import ExperimentalSpectrum, SimplifiedReference
from .reference_index import ReferenceIndex
from .similarity import screen_score, full_score


@dataclass(frozen=True)
class Settings:
    tolerance: float = 0.1
    screen_weights: tuple[float, float, float] = (.60, .20, .20)
    final_weights: tuple[float, float, float] = (.50, .30, .20)
    progression: tuple[tuple[int, int], ...] = ((3, 10), (5, 5), (10, 3), (15, 2))
    close_margin: float = 1.0
    extra_candidates: int = 5
    reference_alternatives: int = 3
    conservative: bool = False
    metadata_policy: str = 'flag'
    precursor_tolerance: float = .1
    collision_energy_tolerance: float = 10.
    minimum_peaks: int = 3
    minimum_score: float = 45.
    strong_score: float = 80.
    strong_coverage: float = .5
    minimum_gap: float = 5.
    canonicalize: bool | None = None

    def __post_init__(self) -> None:
        for name in ('tolerance', 'close_margin', 'precursor_tolerance', 'collision_energy_tolerance',
                     'minimum_score', 'strong_score', 'strong_coverage', 'minimum_gap'):
            value = getattr(self, name)
            if not math.isfinite(value) or value < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if self.strong_coverage > 1 or not self.minimum_score <= self.strong_score <= 100:
            raise ValueError('check acceptance score and coverage limits')
        for weights in (self.screen_weights, self.final_weights):
            if len(weights) != 3 or any(not math.isfinite(w) or w < 0 for w in weights) or not math.isclose(
                    math.fsum(weights), 1, rel_tol=0, abs_tol=1e-10):
                raise ValueError('each set of weights must have three nonnegative numbers summing to 1')
        sizes = [size for size, _ in self.progression]
        if not sizes or sizes[0] != 3 or sizes != sorted(set(sizes)):
            raise ValueError('progression must start at three peaks and increase strictly')
        if any(keep < 1 for _, keep in self.progression) or self.extra_candidates < 0:
            raise ValueError('invalid shortlist limits')
        if self.reference_alternatives < 1 or self.minimum_peaks < 1:
            raise ValueError('reference and peak limits must be positive')
        if self.metadata_policy not in ('flag', 'reject'):
            raise ValueError('metadata policy must be flag or reject')


class ExperimentalIndex:
    """Inverted index that yields only positive-intensity peaks in mass windows."""

    def __init__(self, spectra: dict[str, ExperimentalSpectrum]):
        self.spectra = spectra
        entries = sorted((mz, sid, i) for sid, spectrum in spectra.items()
                         for i, (mz, intensity) in enumerate(spectrum.peaks) if intensity > 0)
        self.masses = [mass for mass, _, _ in entries]
        self.entries = entries

    def candidates(self, peaks: Iterable[tuple[float, float]], tolerance: float) -> dict[str, tuple]:
        found: dict[str, set[int]] = {}
        for mz, intensity in peaks:
            if intensity <= 0:
                continue
            radius = math.nextafter(tolerance, math.inf)
            left = bisect.bisect_left(self.masses, math.nextafter(mz - radius, -math.inf))
            right = bisect.bisect_right(self.masses, math.nextafter(mz + radius, math.inf))
            for mass, sid, ordinal in self.entries[left:right]:
                if abs(mass - mz) <= tolerance:
                    found.setdefault(sid, set()).add(ordinal)
        return {sid: tuple(self.spectra[sid].peaks[i] for i in sorted(indices)) for sid, indices in found.items()}


def structure_key_factory(canonicalize: bool | None) -> tuple[Callable[[str], str], str]:
    if canonicalize is False:
        return lambda smiles: smiles, 'exact SMILES'
    try:
        import rdkit
        from rdkit import Chem, rdBase
    except ImportError as error:
        if canonicalize:
            raise ValueError('RDKit is required for --canonicalize') from error
        return lambda smiles: smiles, 'exact SMILES (RDKit unavailable)'

    @lru_cache(maxsize=16384)
    def canonical(smiles: str) -> str:
        with rdBase.BlockLogs():
            molecule = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(molecule, isomericSmiles=True) if molecule else smiles

    return canonical, f'canonical isomeric SMILES (RDKit {rdkit.__version__}, original text fallback)'


def _row_order(row: dict) -> tuple:
    return (-row['screen_score'], row['row_index'])


def _cutoff(ranked: list, keep: int, extra: int, margin: float, score: Callable) -> int:
    if len(ranked) <= keep:
        return len(ranked)
    boundary = score(ranked[keep - 1])
    limit = keep
    while limit < min(len(ranked), keep + extra) and boundary - score(ranked[limit]) <= margin:
        limit += 1
    return limit


def screen_references(references: Iterable[SimplifiedReference], exp_index: ExperimentalIndex,
                      settings: Settings, checkpoint, key_for: Callable[[str], str],
                      *, progress: Callable[[str], None] = print,
                      interval: int = 500) -> dict[str, dict]:
    """Stream references while bounding retained structures and reference variants."""
    cursor, finished, shortlists = checkpoint.screen_state()
    if finished:
        progress(f'Reusing screening checkpoint at {cursor:,} reference rows')
        return shortlists
    touched = set()
    start = time.perf_counter()
    initial_cursor = cursor
    keep = settings.progression[0][1]

    def save(*, complete: bool = False) -> None:
        checkpoint.save_screen(cursor, {key: shortlists[key] for key in touched}, finished=complete)
        touched.clear()

    def structure_order(entry: tuple[str, list[dict]]) -> tuple:
        key, rows = entry
        return (*_row_order(rows[0]), key)

    for row in references:
        if row.row_index < cursor:
            continue
        found = exp_index.candidates(row.peaks, settings.tolerance)
        if found:
            key = key_for(row.smiles)
            reference = asdict(row)
            reference['peaks'] = [list(peak) for peak in row.peaks]
            for sid, nearby in found.items():
                score = screen_score(row.peaks, nearby, settings.tolerance, settings.screen_weights)
                if not score['matched_peaks']:
                    continue
                shortlist = shortlists.setdefault(sid, {})
                supports = shortlist.setdefault(key, [])
                ordering = (-score['score'], row.row_index)
                if len(supports) >= settings.reference_alternatives and ordering >= _row_order(supports[-1]):
                    continue
                supports.append({**reference, 'screen_score': score['score']})
                supports.sort(key=_row_order)
                del supports[settings.reference_alternatives:]
                if len(shortlist) > keep:
                    ordered = sorted(shortlist.items(), key=structure_order)
                    limit = _cutoff(ordered, keep, settings.extra_candidates, settings.close_margin,
                                    lambda item: item[1][0]['screen_score'])
                    for losing_key, _ in ordered[limit:]:
                        del shortlist[losing_key]
                touched.add(sid)
        cursor = row.row_index + 1
        if cursor % interval == 0:
            save()
            elapsed = max(time.perf_counter() - start, 1e-9)
            progress(f'Screened {cursor:,} reference rows ({(cursor - initial_cursor) / elapsed:.0f} rows/s)')
    save(complete=True)
    return shortlists


def complete_reference_alternatives(references: Iterable[SimplifiedReference],
                                    exp_index: ExperimentalIndex, shortlists: dict, settings: Settings,
                                    checkpoint, key_for: Callable[[str], str], *,
                                    progress: Callable[[str], None] = print, interval: int = 1000) -> None:
    """Restore supporting rows whose structures left and later re-entered the beam."""
    cursor = checkpoint.alternatives_cursor()
    if cursor is None or settings.reference_alternatives == 1 or not shortlists:
        return
    retained_keys = {key for shortlist in shortlists.values() for key in shortlist}
    changed = set()
    for row in references:
        if row.row_index < cursor:
            continue
        key = key_for(row.smiles)
        if key in retained_keys:
            found = exp_index.candidates(row.peaks, settings.tolerance)
            for sid, nearby in found.items():
                alternatives = shortlists.get(sid, {}).get(key)
                if not alternatives or any(a['row_index'] == row.row_index for a in alternatives):
                    continue
                score = screen_score(row.peaks, nearby, settings.tolerance, settings.screen_weights)
                if not score['matched_peaks']:
                    continue
                ordering = (-score['score'], row.row_index)
                if len(alternatives) >= settings.reference_alternatives and ordering >= _row_order(alternatives[-1]):
                    continue
                reference = asdict(row)
                reference['peaks'] = [list(peak) for peak in row.peaks]
                alternatives.append({**reference, 'screen_score': score['score']})
                alternatives.sort(key=_row_order)
                del alternatives[settings.reference_alternatives:]
                changed.add(sid)
        cursor = row.row_index + 1
        if cursor % interval == 0:
            checkpoint.save_alternatives(cursor, {sid: shortlists[sid] for sid in changed})
            changed.clear()
            progress(f'Checked alternate references through row {cursor:,}')
    checkpoint.save_alternatives(None, {sid: shortlists[sid] for sid in changed})


def _metadata_number(value: object) -> tuple[float, str] | None:
    match = re.fullmatch(r'\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*([%a-z]*)\s*',
                         str(value).lower())
    return (float(match[1]), match[2]) if match and math.isfinite(float(match[1])) else None


def _charge(value: object) -> str | None:
    match = re.fullmatch(r'(?:([+-]?)([0-9]+)|([0-9]+)([+-]))', str(value).strip())
    if not match:
        return None
    magnitude = int(match[2] or match[3])
    return str(-magnitude if (match[1] or match[4]) == '-' else magnitude)


def compare_metadata(experimental: dict, record, settings: Settings) -> dict:
    comparisons = {}
    polarity = {'+': 'positive', 'pos': 'positive', 'positive': 'positive',
                '-': 'negative', 'neg': 'negative', 'negative': 'negative'}
    for field in ('precursor_mz', 'polarity', 'charge', 'adduct', 'collision_energy'):
        a, b = experimental.get(field), getattr(record, field, None)
        status = 'unavailable'
        if a is not None and b is not None and str(a).strip() and str(b).strip():
            if field in ('precursor_mz', 'collision_energy'):
                first, second = _metadata_number(a), _metadata_number(b)
                if first and second and first[1] == second[1]:
                    limit = settings.precursor_tolerance if field == 'precursor_mz' else settings.collision_energy_tolerance
                    status = 'agrees' if abs(first[0] - second[0]) <= limit else 'incompatible'
            elif field == 'polarity':
                first, second = polarity.get(str(a).strip().lower()), polarity.get(str(b).strip().lower())
                if first and second:
                    status = 'agrees' if first == second else 'incompatible'
            elif field == 'charge':
                first, second = _charge(a), _charge(b)
                if first and second:
                    status = 'agrees' if first == second else 'incompatible'
            else:
                first, second = (re.sub(r'\s+', '', str(v)) for v in (a, b))
                status = 'agrees' if first == second else 'incompatible'
        comparisons[field] = {'status': status, 'experimental': a, 'reference': b}
    return {'fields': comparisons,
            'conflicts': [name for name, value in comparisons.items() if value['status'] == 'incompatible']}


def _history(stage: int | str, ordered: list, limit: int, default_limit: int) -> dict:
    return {'stage': stage,
            'retained': [c['smiles'] for c, _ in ordered[:limit]],
            'eliminated': [c['smiles'] for c, _ in ordered[limit:]],
            'extras': [c['smiles'] for c, _ in ordered[default_limit:limit]],
            'scores': [{'smiles': c['smiles'], 'score': score,
                        'score_gap': score - ordered[i+1][1] if i+1 < len(ordered) else None}
                       for i, (c, score) in enumerate(ordered)]}


def refine_spectrum(experiment: ExperimentalSpectrum, shortlist: dict[str, list[dict]],
                    index: ReferenceIndex, settings: Settings) -> dict:
    """Refine compatible full records without mixing alternative spectra."""
    candidates = []
    active = []
    for key, rows in sorted(shortlist.items(), key=lambda item: (*_row_order(item[1][0]), item[0])):
        candidate = {'structure_key': key, 'smiles': rows[0]['smiles'], 'reference_id': None,
                     'stage_scores': {'3': rows[0]['screen_score']}, 'stage_evidence': {},
                     'alternatives': [], 'association_issues': [], 'eliminated_stage': None,
                     'final': None, 'rank': None}
        candidates.append(candidate)
        seen_offsets = set()
        for row in rows:
            fingerprint = SimplifiedReference(**{k: v for k, v in row.items() if k != 'screen_score'})
            records = index.associate(fingerprint)
            if not records:
                candidate['association_issues'].append({'row_index': fingerprint.row_index, 'reason': 'no verified MGF association'})
            if len(records) > 1:
                candidate['association_issues'].append({'row_index': fingerprint.row_index, 'reason': 'multiple compatible MGF records',
                                                        'byte_offsets': [r.byte_offset for r in records]})
            for record in records:
                if record.byte_offset in seen_offsets:
                    continue
                seen_offsets.add(record.byte_offset)
                metadata = compare_metadata(experiment.metadata, record, settings)
                rejected = settings.metadata_policy == 'reject' and bool(metadata['conflicts'])
                alternative = {'reference_id': record.reference_id, 'byte_offset': record.byte_offset,
                               'simplified_row': fingerprint.row_index, 'stage_scores': {'3': row['screen_score']},
                               'metadata': metadata, 'rejected': rejected}
                candidate['alternatives'].append(alternative)
                if not rejected:
                    active.append((candidate, record, alternative))
        if not any(item[0] is candidate for item in active):
            candidate['eliminated_stage'] = 'reference association/metadata'
        if len(candidate['alternatives']) == 1:
            candidate['reference_id'] = candidate['alternatives'][0]['reference_id']
    initial = [(c, c['stage_scores']['3']) for c in candidates]
    history = [_history(3, initial, len(initial), settings.progression[0][1])]
    original_active = active.copy()
    for size, keep in settings.progression[1:]:
        best = {}
        for candidate, record, alternative in active:
            reference = sorted(index.get_peaks(record), key=lambda peak: (-peak[1], -peak[0]))[:size]
            score = screen_score(reference, experiment.peaks, settings.tolerance, settings.screen_weights)
            alternative['stage_scores'][str(size)] = score['score']
            key = candidate['structure_key']
            if key not in best or score['score'] > best[key][1]:
                best[key] = candidate, score['score']
                candidate['stage_scores'][str(size)] = score['score']
                candidate['stage_evidence'][str(size)] = {**score, 'reference_id': record.reference_id,
                                                         'byte_offset': record.byte_offset}
        ordered = sorted(best.values(), key=lambda item: (-item[1], item[0]['structure_key']))
        if not ordered:
            break
        limit = _cutoff(ordered, keep, settings.extra_candidates, settings.close_margin, lambda item: item[1])
        history.append(_history(size, ordered, limit, keep))
        retained = {item[0]['structure_key'] for item in ordered[:limit]}
        for candidate, _ in ordered[limit:]:
            candidate['eliminated_stage'] = size
        active = [item for item in active if item[0]['structure_key'] in retained]

    best_final = {}
    for candidate, record, alternative in (original_active if settings.conservative else active):
        peaks = index.get_peaks(record)
        if not peaks:
            continue
        score = full_score(peaks, experiment.peaks, settings.tolerance, settings.final_weights)
        alternative['final'] = score
        key = candidate['structure_key']
        rank = (-score['score'], len(alternative['metadata']['conflicts']), record.byte_offset)
        if key not in best_final or rank < best_final[key]:
            best_final[key] = rank
            candidate.update(final=score, reference_id=record.reference_id, reference_offset=record.byte_offset,
                             reference_peaks=peaks, metadata=alternative['metadata'])
            if record.smiles:
                candidate['matched_reference_smiles'] = record.smiles
    finalists = sorted((candidate for candidate in candidates if candidate['final'] is not None),
                       key=lambda c: (*best_final[c['structure_key']], c['structure_key']))
    for i, candidate in enumerate(finalists, start=1):
        candidate['rank'] = i
    history.append(_history('all', [(c, c['final']['score']) for c in finalists], len(finalists), len(finalists)))
    best = finalists[0] if finalists else None
    second = finalists[1] if len(finalists) > 1 else None
    gap = best['final']['score'] - second['final']['score'] if second else None
    category = 'Unresolved'
    reason = 'No shortlist candidate could be scored on a full reference spectrum.'
    if best:
        evidence = best['final']
        if evidence['matched_peaks'] < settings.minimum_peaks or evidence['score'] < settings.minimum_score:
            reason = 'The best candidate did not meet the configured minimum score or peak count.'
        elif gap is not None and gap < settings.minimum_gap:
            category, reason = 'Ambiguous', 'The top two distinct structures are within the configured score margin.'
        elif best['metadata']['conflicts']:
            reason = 'The leading candidate has incompatible metadata under the configured comparison rules.'
        elif (evidence['score'] >= settings.strong_score and evidence['reference_coverage'] >= settings.strong_coverage
              and gap is not None and not best['association_issues']
              and sum(i > 0 for _, i in experiment.peaks) >= max(5, settings.minimum_peaks)):
            category, reason = 'Strong candidate', 'The candidate meets the configured score, coverage and margin criteria.'
        else:
            category, reason = 'Preliminary candidate', 'The full-spectrum score meets the configured minimum criteria.'
    return {'spectrum_id': experiment.spectrum_id, 'category': category, 'reason': reason,
            'score_gap': gap, 'candidates': candidates, 'history': history,
            'best': best, 'second': second, 'experimental_peaks': experiment.peaks,
            'experimental_metadata': experiment.metadata,
            'extraction_quality': experiment.metadata.get('extraction_quality'),
            'limited_experimental_information': sum(i > 0 for _, i in experiment.peaks) < max(5, settings.minimum_peaks)}
