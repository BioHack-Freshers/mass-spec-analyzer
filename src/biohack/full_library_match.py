"""Indexed, one-worker screening of a three-peak library against local spectra.

Outputs are private derived challenge data. Scores are experimental screening
scores, not molecular identifications. No external services are contacted.
"""
from __future__ import annotations
import argparse
import bisect
import csv
import hashlib
import functools
import json
import math
import os
from pathlib import Path
import resource
import sqlite3
import sys
import time

from biohack.revised_reference_match import score_spectrum
from biohack.single_reference_match import read_spectra

TOLERANCES = (0.1, 0.25)
VERSION = 1


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def iter_reference(path: Path):
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        required = {'SMILES', *(f'{key}_{n}' for key in ('mz', 'intensity') for n in (1, 2, 3))}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError('reference CSV missing required SMILES or peak columns')
        for index, row in enumerate(reader):
            try:
                smiles = row['SMILES'].strip()
                peaks = [(float(row[f'mz_{i}']), float(row[f'intensity_{i}'])) for i in (1, 2, 3)]
                if not smiles or any(not math.isfinite(m) or m <= 0 or not math.isfinite(i) or i <= 0 for m, i in peaks):
                    raise ValueError('missing SMILES or invalid peak')
            except (TypeError, ValueError, KeyError) as exc:
                raise ValueError(f'invalid reference data row {index}: {exc}') from exc
            yield index, smiles, peaks


class MassIndex:
    def __init__(self, spectra: dict[str, list[tuple[float, float]]]):
        self.spectra = spectra
        self.ids = sorted(spectra)
        entries = sorted((mass, sid, n) for sid, peaks in spectra.items()
                         for n, (mass, intensity) in enumerate(peaks) if intensity > 0)
        self.masses = [item[0] for item in entries]
        self.entries = entries
        self.total_intensity = {sid: sum(intensity for _, intensity in peaks) for sid, peaks in spectra.items()}
        self.intensity_norm = {sid: math.hypot(*(intensity for _, intensity in peaks)) for sid, peaks in spectra.items()}

    def candidates(self, reference, tolerance: float) -> dict[str, list[tuple[float, float]]]:
        found: dict[str, set[int]] = {}
        for mass, _ in reference:
            left = bisect.bisect_left(self.masses, math.nextafter(mass - tolerance, -math.inf))
            right = bisect.bisect_right(self.masses, math.nextafter(mass + tolerance, math.inf))
            for _, sid, ordinal in self.entries[left:right]:
                found.setdefault(sid, set()).add(ordinal)
        return {sid: [self.spectra[sid][i] for i in sorted(indices)] for sid, indices in found.items()}


def _matched_detail(result: dict, total_intensity: float) -> dict:
    matches = [p for p in result['matches'] if p['experimental_mz'] is not None]
    errors = [p['absolute_mass_error'] for p in matches]
    return {'similarity_percent': result['similarity_percent'],
            'matched_peaks': result['matched_peaks'], 'coverage': result['coverage'],
            'mass_accuracy': result['mass_accuracy'], 'intensity_similarity': result['intensity_similarity'],
            'explained_experimental_intensity': sum(p['experimental_intensity'] for p in matches) / total_intensity if total_intensity else 0.,
            'mean_absolute_mass_error': sum(errors)/len(errors) if errors else None,
            'matches': result['matches']}


def benchmark(reference_path: Path, spectra_path: Path, output_dir: Path, count: int = 1000) -> dict:
    """Compare indexed with exhaustive revised-score outputs for every pair."""
    if count <= 0: raise ValueError('benchmark count must be positive')
    spectra = read_spectra(spectra_path)
    index = MassIndex(spectra)
    started = time.perf_counter(); comparisons = 0; indexed = 0; processed = 0
    for row, _, reference in iter_reference(reference_path):
        if row >= count: break
        for tolerance in TOLERANCES:
            selected = index.candidates(reference, tolerance)
            indexed += len(selected)
            for sid, spectrum in spectra.items():
                # Check all zero as well as nonzero comparisons, so missing index
                # hits cannot be overlooked.
                expected = score_spectrum(reference, spectrum, tolerance)
                actual = score_spectrum(reference, selected[sid], tolerance) if sid in selected else None
                if actual is None:
                    if expected['matched_peaks'] != 0 or expected['similarity_percent'] != 0:
                        raise AssertionError(f'index missed match at row {row}, spectrum {sid}, tolerance {tolerance}')
                elif (expected['matched_peaks'] != actual['matched_peaks'] or
                      expected['three_match_possible'] != actual['three_match_possible'] or
                      any(not math.isclose(expected[key], actual[key], rel_tol=0., abs_tol=1e-10)
                          for key in ('similarity_percent', 'coverage', 'mass_accuracy', 'intensity_similarity')) or
                      expected['matches'] != actual['matches']):
                    raise AssertionError(f'indexed score mismatch at row {row}, spectrum {sid}, tolerance {tolerance}')
                comparisons += 1
        processed += 1
        if processed % 50 == 0: print(f'Benchmark {processed}/{count} references; elapsed {time.perf_counter()-started:.1f}s',flush=True)
    if processed != count: raise ValueError(f'reference contains only {processed} rows; need {count}')
    result = {'passed': True, 'reference_sha256': sha256(reference_path), 'spectra_sha256': sha256(spectra_path),
              'reference_rows': processed, 'experimental_spectra': len(spectra), 'tolerances': list(TOLERANCES),
              'exhaustive_comparisons': comparisons, 'indexed_comparisons': indexed,
              'seconds': time.perf_counter()-started, 'algorithm_version': VERSION}
    output_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    target=output_dir/'benchmark.json'; tmp=output_dir/'.benchmark.tmp'
    tmp.write_text(json.dumps(result, indent=2)); os.replace(tmp,target)
    print('Benchmark passed:', json.dumps(result), flush=True)
    return result


def _structure_key_factory():
    try:
        from rdkit import Chem
    except ImportError:
        return lambda smiles: smiles, 'exact SMILES text (RDKit unavailable)'
    @functools.lru_cache(maxsize=200_000)
    def canonical(smiles):
        mol=Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True) if mol else smiles
    return canonical, 'RDKit canonical isomeric SMILES; invalid strings use original text'


def run_screen(reference_path: Path, spectra_path: Path, output_dir: Path, *, checkpoint_interval: int = 250) -> dict:
    if checkpoint_interval < 1: raise ValueError('checkpoint interval must be positive')
    bench_path=output_dir/'benchmark.json'
    if not bench_path.is_file(): raise ValueError('run benchmark successfully before full screening')
    bench=json.loads(bench_path.read_text())
    ref_hash, spectrum_hash=sha256(reference_path),sha256(spectra_path)
    if not bench.get('passed') or bench.get('reference_rows',0) < 1000 or bench.get('reference_sha256') != ref_hash or bench.get('spectra_sha256') != spectrum_hash or bench.get('algorithm_version') != VERSION:
        raise ValueError('benchmark is missing, inadequate, stale, or belongs to different inputs')
    spectra=read_spectra(spectra_path); index=MassIndex(spectra)
    key_for, key_method=_structure_key_factory()
    output_dir.mkdir(parents=True,exist_ok=True,mode=0o700)
    db=sqlite3.connect(output_dir/'checkpoint.sqlite3')
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)')
    db.execute('CREATE TABLE IF NOT EXISTS candidates (tol TEXT NOT NULL, spectrum TEXT NOT NULL, value TEXT NOT NULL, PRIMARY KEY(tol,spectrum))')
    db.execute('CREATE TABLE IF NOT EXISTS molecules (structure_key TEXT PRIMARY KEY)')
    meta=dict(db.execute('SELECT key,value FROM meta'))
    fingerprint=json.dumps({'reference':ref_hash,'spectra':spectrum_hash,'version':VERSION,'structure_key':key_method},sort_keys=True)
    if meta and meta.get('fingerprint') != fingerprint:
        raise ValueError('checkpoint was created from different inputs or structure-key method')
    state={(float(t),sid):json.loads(value) for t,sid,value in db.execute('SELECT tol,spectrum,value FROM candidates')}
    total_rows=int(meta.get('processed','0')); indexed_comparisons=int(meta.get('indexed_comparisons','0'))
    elapsed_saved=float(meta.get('elapsed_seconds','0')); start=time.perf_counter()
    pending_molecules=set()
    def checkpoint(processed):
        elapsed=elapsed_saved+time.perf_counter()-start
        with db:
            db.executemany('INSERT OR REPLACE INTO candidates(tol,spectrum,value) VALUES (?,?,?)',
                           [(str(t),sid,json.dumps(values,separators=(',',':'),allow_nan=False)) for (t,sid),values in state.items()])
            db.executemany('INSERT OR IGNORE INTO molecules(structure_key) VALUES (?)',[(s,) for s in pending_molecules])
            db.executemany('INSERT OR REPLACE INTO meta(key,value) VALUES (?,?)',[
                ('fingerprint',fingerprint),('processed',str(processed)),('indexed_comparisons',str(indexed_comparisons)),('elapsed_seconds',str(elapsed))])
        pending_molecules.clear()
        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak_bytes=peak if sys.platform=='darwin' else peak*1024
        print(f'References {processed:,}; indexed comparisons {indexed_comparisons:,}; elapsed {elapsed:.1f}s; '
              f'{processed/max(elapsed,1e-9):.1f} refs/s; peak process RSS {peak_bytes/1024**2:.1f} MiB',flush=True)
    processed=total_rows
    for row, smiles, reference in iter_reference(reference_path):
        if row < total_rows: continue
        structure_key=key_for(smiles);pending_molecules.add(structure_key)
        for tolerance in TOLERANCES:
            possible=index.candidates(reference,tolerance)
            indexed_comparisons += len(possible)
            for sid, peaks in possible.items():
                result=score_spectrum(reference,peaks,tolerance)
                if result['matched_peaks']==0: continue
                detail=_matched_detail(result,index.total_intensity[sid])
                candidate={'smiles':smiles,'structure_key':structure_key,'reference_row':row,
                           'reference_peaks':reference, **detail}
                key=(tolerance,sid); current=state.setdefault(key,[])
                previous=next((c for c in current if c['structure_key']==structure_key),None)
                rank=lambda c:(c['similarity_percent'],c['matched_peaks'],-c['mean_absolute_mass_error'],-c['reference_row'])
                if previous is not None:
                    if rank(candidate)>rank(previous): current.remove(previous)
                    else: continue
                if len(current)<10:current.append(candidate)
                else:
                    worst=min(current,key=rank)
                    if rank(candidate)>rank(worst):current.remove(worst);current.append(candidate)
        processed=row+1
        if processed % checkpoint_interval == 0:checkpoint(processed)
    checkpoint(processed)
    unique=db.execute('SELECT COUNT(*) FROM molecules').fetchone()[0]
    elapsed=elapsed_saved+time.perf_counter()-start
    peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_bytes=peak if sys.platform=='darwin' else peak*1024
    output={'metadata':{'reference_rows':processed,'unique_reference_molecules':unique,'structure_key_method':key_method,
                        'experimental_spectra':len(spectra),'tolerances':list(TOLERANCES),
                        'indexed_comparisons':indexed_comparisons,
                        'comparisons_avoided':processed*len(spectra)*len(TOLERANCES)-indexed_comparisons,
                        'elapsed_seconds':elapsed,'peak_rss_bytes':peak_bytes,
                        'reference_sha256':ref_hash,'spectra_sha256':spectrum_hash,
                        'experimental_note':'candidate screening; no full-spectrum validation or precursor verification implied'},
            'tolerances':{}}
    rank=lambda c:(-c['similarity_percent'],-c['matched_peaks'],c['mean_absolute_mass_error'],c['reference_row'])
    for tolerance in TOLERANCES:
        output['tolerances'][str(tolerance)]={sid:sorted(state.get((tolerance,sid),[]),key=rank) for sid in index.ids}
    temp=output_dir/'.screening.tmp';temp.write_text(json.dumps(output,allow_nan=False));os.chmod(temp,0o600);os.replace(temp,output_dir/'screening.json')
    db.close();return output['metadata']


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,default=Path('cache/library_top3.csv'))
    parser.add_argument('--spectra',type=Path,default=Path('cache/stage5_results/experimental_combined_v2/combined_spectra.csv'))
    parser.add_argument('--output-dir',type=Path,default=Path('cache/full_library_match'))
    parser.add_argument('--benchmark-only',action='store_true')
    args=parser.parse_args()
    roots=[(Path.cwd()/x).resolve() for x in ('cache','outputs')]
    if not any(root in args.output_dir.resolve().parents for root in roots):parser.error('output must be within private cache/ or outputs/')
    try:
        bench=args.output_dir/'benchmark.json'
        if not bench.exists():benchmark(args.reference,args.spectra,args.output_dir)
        if not args.benchmark_only:print('Screening complete:',json.dumps(run_screen(args.reference,args.spectra,args.output_dir)),flush=True)
    except (OSError,ValueError,AssertionError,sqlite3.Error) as e:parser.exit(2,f'Error: {e}\n')

if __name__=='__main__': main()
