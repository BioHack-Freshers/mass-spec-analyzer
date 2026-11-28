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
from .reference_index import ReferenceIndex, strongest_peaks
from .peak_alignment import mass_tolerance
from .similarity import COMBINED_WEIGHTS, MODELS, model_alpha, prepare_spectrum, score_model


@dataclass(frozen=True)
class Settings:
    tolerance: float = 0.1
    ppm: float | None = None
    alpha: float = .5
    model: str = 'combined_penalty'
    combined_weights: tuple[float, float, float, float, float] = COMBINED_WEIGHTS
    penalty_peaks: int = 5
    sparse_peaks: int = 3
    sparse_minimum_peaks: int = 2
    sparse_minimum_score: float = 60.
    screen_weights: tuple[float, float, float] = (.60, .20, .20)
    final_weights: tuple[float, float, float] = (.50, .30, .20)
    progression: tuple[tuple[int, int], ...] = ((3, 200), (5, 100), (10, 50), (15, 20))
    close_margin: float = 1.0
    extra_candidates: int = 5
    reference_alternatives: int = 3
    conservative: bool = False
    metadata_policy: str = 'reject'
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
                     'minimum_score', 'strong_score', 'strong_coverage', 'minimum_gap', 'sparse_minimum_score'):
            value = getattr(self, name)
            if not math.isfinite(value) or value < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if self.strong_coverage > 1 or not self.minimum_score <= self.strong_score <= 100 or self.sparse_minimum_score > 100:
            raise ValueError('check acceptance score and coverage limits')
        if self.ppm is not None and (not math.isfinite(self.ppm) or self.ppm < 0):
            raise ValueError('ppm must be finite and nonnegative')
        if self.model not in MODELS or self.alpha not in (0, .25, .5, .75, 1):
            raise ValueError('unknown score model or intensity power')
        for weights, size in ((self.screen_weights, 3), (self.final_weights, 3), (self.combined_weights, 5)):
            if len(weights) != size or any(not math.isfinite(w) or w < 0 for w in weights) or not math.isclose(
                    math.fsum(weights), 1, rel_tol=0, abs_tol=1e-10):
                raise ValueError(f'expected {size} nonnegative weights summing to 1')
        sizes = [size for size, _ in self.progression]
        if not sizes or sizes[0] != 3 or sizes != sorted(set(sizes)):
            raise ValueError('progression must start at three peaks and increase strictly')
        if any(keep < 1 for _, keep in self.progression) or self.extra_candidates < 0:
            raise ValueError('invalid shortlist limits')
        if self.reference_alternatives < 1 or self.minimum_peaks < 1:
            raise ValueError('reference and peak limits must be positive')
        if self.penalty_peaks < 0 or not 2 <= self.sparse_minimum_peaks <= self.sparse_peaks:
            raise ValueError('invalid evidence penalty or sparse peak limits')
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
        found = self.neighbors(tuple(peaks), tolerance)
        return {sid: tuple(self.spectra[sid].peaks[i] for i in sorted({i for column in columns for i in column}))
                for sid, columns in found.items()}

    def neighbors(self, peaks: tuple, tolerance: float, ppm: float | None = None,
                  *, allowed: set[str] | None = None) -> dict[str, list[list[int]]]:
        """Return eligible experimental peak indices by reference peak and spectrum."""
        found: dict[str, list[list[int]]] = {}
        for peak_index, (mz, intensity) in enumerate(peaks):
            if intensity <= 0:
                continue
            width = mass_tolerance(mz, tolerance, ppm)
            radius = math.nextafter(width, math.inf)
            left = bisect.bisect_left(self.masses, math.nextafter(mz - radius, -math.inf))
            right = bisect.bisect_right(self.masses, math.nextafter(mz + radius, math.inf))
            for mass, sid, ordinal in self.entries[left:right]:
                if abs(mass - mz) <= width and (allowed is None or sid in allowed):
                    if sid not in found:
                        found[sid] = [[] for _ in peaks]
                    found[sid][peak_index].append(ordinal)
        return found


def _score(settings: Settings, reference, experimental, *, screening: bool,
           neighbor_indices=None, prepared_reference=None, prepared_experiment=None,
           include_mass_errors: bool = True) -> dict:
    return score_model(reference, experimental, settings.tolerance, ppm=settings.ppm,
                       alpha=settings.alpha, model=settings.model, weights=settings.combined_weights,
                       penalty_peaks=settings.penalty_peaks, sparse_peaks=settings.sparse_peaks,
                       screening=screening, screen_weights=settings.screen_weights,
                       legacy_weights=settings.final_weights, neighbor_indices=neighbor_indices,
                       prepared_reference=prepared_reference, prepared_experiment=prepared_experiment,
                       include_mass_errors=include_mass_errors)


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


class _ScreenBeam:
    """Maintain a score-ordered, bounded shortlist without sorting it per hit."""

    def __init__(self, shortlist: dict[str, list[dict]], settings: Settings):
        self.rows = shortlist
        self.rank = sorted((*_row_order(rows[0]), key) for key, rows in shortlist.items())
        self.settings = settings

    def consider(self, key: str, reference: dict, score: float) -> bool:
        position = (-score, reference['row_index'], key)
        existing = self.rows.get(key)
        keep = self.settings.progression[0][1]
        if existing:
            if (len(existing) >= self.settings.reference_alternatives
                    and position[:2] >= _row_order(existing[-1])):
                return False
            old_position = (*_row_order(existing[0]), key)
            existing.append({**reference, 'screen_score': score})
            existing.sort(key=_row_order)
            del existing[self.settings.reference_alternatives:]
            if position >= old_position:
                return True
            self.rank.pop(bisect.bisect_left(self.rank, old_position))
        else:
            if len(self.rank) >= keep:
                if position[0] > self.rank[keep - 1][0] + self.settings.close_margin:
                    return False
                if len(self.rank) >= keep + self.settings.extra_candidates and position >= self.rank[-1]:
                    return False
            self.rows[key] = [{**reference, 'screen_score': score}]
        bisect.insort(self.rank, position)
        limit = _cutoff(self.rank, keep, self.settings.extra_candidates, self.settings.close_margin, lambda row: -row[0])
        for removed in self.rank[limit:]:
            del self.rows[removed[2]]
        del self.rank[limit:]
        return True


def screen_references(references: Iterable[SimplifiedReference], exp_index: ExperimentalIndex,
                      settings: Settings, checkpoint, key_for: Callable[[str], str],
                      *, progress: Callable[[str], None] = print,
                      interval: int = 500,
                      eligible: Callable[[str, SimplifiedReference, str], bool] | None = None) -> dict[str, dict]:
    """Stream references while bounding retained structures and reference variants."""
    cursor, finished, shortlists = checkpoint.screen_state()
    if finished:
        progress(f'Reusing screening checkpoint at {cursor:,} reference rows')
        return shortlists
    touched = set()
    start = time.perf_counter()
    initial_cursor = cursor
    alpha = model_alpha(settings.model, settings.alpha)
    prepared = {sid: prepare_spectrum(spectrum.peaks, alpha) for sid, spectrum in exp_index.spectra.items()}
    beams = {sid: _ScreenBeam(shortlists.setdefault(sid, {}), settings) for sid in exp_index.spectra}

    def save(*, complete: bool = False) -> None:
        checkpoint.save_screen(cursor, {key: shortlists[key] for key in touched}, finished=complete)
        touched.clear()

    for row in references:
        if row.row_index < cursor:
            continue
        found = exp_index.neighbors(row.peaks, settings.tolerance, settings.ppm)
        if found:
            key = key_for(row.smiles)
            reference = asdict(row)
            reference['peaks'] = [list(peak) for peak in row.peaks]
            prepared_reference = prepare_spectrum(row.peaks, alpha)
            for sid, neighbors in found.items():
                if eligible is not None and not eligible(sid, row, key):
                    continue
                score = _score(settings, row.peaks, exp_index.spectra[sid].peaks, screening=True,
                               neighbor_indices=neighbors, prepared_reference=prepared_reference,
                               prepared_experiment=prepared[sid], include_mass_errors=False)
                if not score['matched_peaks']:
                    continue
                if beams[sid].consider(key, reference, score['score']):
                    touched.add(sid)
        cursor = row.row_index + 1
        if cursor % interval == 0:
            save()
            elapsed = max(time.perf_counter() - start, 1e-9)
            progress(f'Screened {cursor:,} reference rows ({(cursor - initial_cursor) / elapsed:.0f} rows/s)')
    save(complete=True)
    return {sid: shortlist for sid, shortlist in shortlists.items() if shortlist}


def complete_reference_alternatives(references: Iterable[SimplifiedReference],
                                    exp_index: ExperimentalIndex, shortlists: dict, settings: Settings,
                                    checkpoint, key_for: Callable[[str], str], *,
                                    progress: Callable[[str], None] = print, interval: int = 1000,
                                    eligible: Callable[[str, SimplifiedReference, str], bool] | None = None) -> None:
    """Restore supporting rows whose structures left and later re-entered the beam."""
    cursor = checkpoint.alternatives_cursor()
    if cursor is None or settings.reference_alternatives == 1 or not shortlists:
        return
    spectra_by_key: dict[str, set[str]] = {}
    for sid, shortlist in shortlists.items():
        for key in shortlist:
            spectra_by_key.setdefault(key, set()).add(sid)
    alpha = model_alpha(settings.model, settings.alpha)
    prepared = {sid: prepare_spectrum(exp_index.spectra[sid].peaks, alpha) for sid in shortlists}
    changed = set()
    for row in references:
        if row.row_index < cursor:
            continue
        key = key_for(row.smiles)
        if key in spectra_by_key:
            found = exp_index.neighbors(row.peaks, settings.tolerance, settings.ppm, allowed=spectra_by_key[key])
            prepared_reference = prepare_spectrum(row.peaks, alpha) if found else None
            for sid, neighbors in found.items():
                alternatives = shortlists[sid][key]
                if (any(a['row_index'] == row.row_index for a in alternatives)
                        or (eligible is not None and not eligible(sid, row, key))):
                    continue
                score = _score(settings, row.peaks, exp_index.spectra[sid].peaks, screening=True,
                               neighbor_indices=neighbors, prepared_reference=prepared_reference,
                               prepared_experiment=prepared[sid], include_mass_errors=False)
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
            'conflicts': [name for name, value in comparisons.items()
                          if name != 'collision_energy' and value['status'] == 'incompatible'],
            'warnings': ['collision_energy'] if comparisons['collision_energy']['status'] == 'incompatible' else []}


def _history(stage: int | str, ordered: list, limit: int, default_limit: int) -> dict:
    return {'stage': stage,
            'retained': [c['smiles'] for c, _ in ordered[:limit]],
            'retained_structure_keys': [c['structure_key'] for c, _ in ordered[:limit]],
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
    alpha = model_alpha(settings.model, settings.alpha)
    prepared_experiment = prepare_spectrum(experiment.peaks, alpha)
    for key, rows in sorted(shortlist.items(), key=lambda item: (*_row_order(item[1][0]), item[0])):
        candidate = {'structure_key': key, 'smiles': rows[0]['smiles'], 'reference_id': None,
                     'stage_scores': {'3': rows[0]['screen_score']}, 'stage_evidence': {},
                     'alternatives': [], 'association_issues': [], 'eliminated_stage': None,
                     'final': None, 'rank': None}
        candidates.append(candidate)
        seen_offsets = set()
        previous_active_count = len(active)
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
        if len(active) == previous_active_count:
            candidate['eliminated_stage'] = 'reference association/metadata'
        if len(candidate['alternatives']) == 1:
            candidate['reference_id'] = candidate['alternatives'][0]['reference_id']
    initial = [(c, c['stage_scores']['3']) for c in candidates]
    history = [_history(3, initial, len(initial), settings.progression[0][1])]
    original_active = active.copy()
    for size, keep in settings.progression[1:]:
        best = {}
        for candidate, record, alternative in active:
            reference = strongest_peaks(index.get_peaks(record), size)
            score = _score(settings, reference, experiment.peaks, screening=True,
                           prepared_experiment=prepared_experiment, include_mass_errors=False)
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
        score = _score(settings, peaks, experiment.peaks, screening=False,
                       prepared_experiment=prepared_experiment)
        alternative['final'] = {key: value for key, value in score.items() if key not in ('pairs', 'mass_errors')}
        key = candidate['structure_key']
        rank = (-score['score'], len(alternative['metadata']['conflicts']), -score['matched_peaks'],
                record.byte_offset)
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
    positive_peaks = sum(i > 0 for _, i in experiment.peaks)
    sparse = positive_peaks <= settings.sparse_peaks
    if best:
        evidence = best['final']
        if best['metadata']['conflicts']:
            reason = 'The leading candidate has incompatible metadata under the configured comparison rules.'
        elif sparse and (evidence['matched_peaks'] < settings.sparse_minimum_peaks
                         or evidence['matched_peaks'] != positive_peaks
                         or evidence['unadjusted_score'] < settings.sparse_minimum_score):
            reason = 'Sparse spectrum lacks sufficient matched fragments or raw similarity for a preliminary candidate.'
        elif not sparse and (evidence['matched_peaks'] < settings.minimum_peaks
                             or evidence['score'] < settings.minimum_score):
            reason = 'The best candidate did not meet the configured minimum score or peak count.'
        elif gap is not None and gap < settings.minimum_gap:
            category, reason = 'Ambiguous', 'The top two distinct structures are within the configured score margin.'
        elif sparse:
            category, reason = 'Preliminary candidate', 'Sparse spectrum passed the sparse-specific thresholds.'
        elif (evidence['score'] >= settings.strong_score and evidence['reference_coverage'] >= settings.strong_coverage
              and evidence['experimental_coverage'] >= settings.strong_coverage
              and gap is not None and not best['association_issues']
              and positive_peaks >= max(5, settings.minimum_peaks)):
            category, reason = 'Strong candidate', 'The candidate meets the configured score, coverage and margin criteria.'
        else:
            category, reason = 'Preliminary candidate', 'The full-spectrum score meets the configured minimum criteria.'
    return {'spectrum_id': experiment.spectrum_id, 'category': category, 'reason': reason,
            'score_gap': gap, 'candidates': candidates, 'history': history,
            'best': best, 'second': second, 'experimental_peaks': experiment.peaks,
            'experimental_metadata': experiment.metadata,
            'extraction_quality': experiment.metadata.get('extraction_quality'),
            'limited_experimental_information': sparse,
            'scoring': {'model': settings.model, 'alpha': alpha,
                        'absolute_tolerance': settings.tolerance if settings.ppm is None else None,
                        'ppm': settings.ppm, 'combined_weights': settings.combined_weights,
                        'screen_weights': settings.screen_weights, 'legacy_weights': settings.final_weights,
                        'penalty_peaks': settings.penalty_peaks, 'sparse_peaks': settings.sparse_peaks,
                        'sparse_minimum_peaks': settings.sparse_minimum_peaks,
                        'sparse_minimum_score': settings.sparse_minimum_score}}
