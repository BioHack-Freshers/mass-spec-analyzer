"""Build private Stage 4 spreadsheets from accepted experimental checkpoints.

Stage 3 preliminary spectra have priority and are preserved. Competing Stage 4
results for those spectrum IDs are retained in QC rather than mixed into them.
Confidence categories represent heuristic classifications, not probabilities.
"""
from __future__ import annotations

import csv
import html
import json
from collections import Counter
from pathlib import Path

from biohack.spreadsheet_export import export_results
from biohack.stage3_export import collect_stage3_records


HEADERS = ['Spectrum ID', 'm/z', 'Relative intensity']


def collect_results(stage3_dir: Path, stage4_dir: Path, manifest_path: Path | None = None) -> tuple[list[dict], list[dict]]:
    """Combine original Stage 3 records with Stage 4 checkpoint evidence.

    Stage 4 checkpoint schema: image, spectrum_id, status A/B/C, peaks, reason,
    score, score_margin, hypotheses, elapsed_seconds. A/B rows are included only
    if they actually contain numerical peak measurements; C never contributes.
    """
    old, old_qc = collect_stage3_records([stage3_dir])
    rows = [{'spectrum_id': r['spectrum_id'], 'mz': r['mz'],
             'relative_intensity': r['relative_intensity'],
             'classification': 'B', 'verified': True} for r in old]
    original_ids = {r['spectrum_id'] for r in rows}
    new_by_image = {}
    if not Path(stage4_dir).is_dir():
        raise ValueError(f'Stage 4 checkpoint directory does not exist: {stage4_dir}')
    for path in sorted(Path(stage4_dir).glob('*.json')):
        d = json.loads(path.read_text(encoding='utf-8'))
        name = d.get('image')
        if not isinstance(name, str) or not name:
            raise ValueError(f'checkpoint missing image: {path}')
        if name in new_by_image:
            raise ValueError(f'duplicate checkpoint for image: {name}')
        new_by_image[name] = d
    qc = []
    # Supersede earlier unresolved status when a Stage 4 attempt exists. Keep
    # prior successful spectra and their original classification unchanged.
    for q in old_qc:
        if q['image'] not in new_by_image or q.get('status') in ('high', 'preliminary'):
            qc.append({'image': q['image'], 'spectrum_id': q['spectrum_id'],
                       'status': 'B' if q['status'] == 'preliminary' else ('A' if q['status'] == 'high' else 'C'),
                       'reason': q.get('reason', ''), 'source': 'stage3',
                       'peak_count': q.get('peak_count', 0),
                       'diagnostics': q.get('diagnostics', {}),
                       'intensity_method': 'peak-height normalisation' if q.get('status') == 'preliminary' else 'unavailable',
                       'linearity': 'assumed, not independently verified' if q.get('status') == 'preliminary' else 'unknown',
                       'baseline_confidence': 'preliminary', 'mass_calibration_confidence': 'preliminary',
                       'panel_boundary_confidence': 'unverified'})
    seen_new_ids = set()
    panel_owner = {}
    for name, item in new_by_image.items():
        status = item.get('status', 'C')
        if status not in ('A', 'B', 'C'):
            raise ValueError(f'invalid Stage 4 status for {name}: {status}')
        spectrum_id = item.get('spectrum_id') or Path(name).stem
        peaks = item.get('peaks') or []
        reason = item.get('reason', '')
        if spectrum_id in original_ids:
            prior = next((q for q in qc if q['image'] == name and q['status'] in ('A', 'B')), None)
            if prior is not None:
                prior['stage4_overlap'] = {'reason': 'Stage 3 spectrum retained; Stage 4 excluded',
                                           'score': item.get('score'), 'hypotheses': item.get('hypotheses', [])}
                continue
            # Do not append or replace: mixing separate algorithms into a
            # single spectrum can create duplicates or incompatible panels.
            status = 'C'
            reason = 'Stage 3 spectrum retained; overlapping Stage 4 result excluded'
        elif status in ('A', 'B') and not peaks:
            status = 'C'; reason = 'no complete peak measurements'
        elif status in ('A', 'B'):
            if spectrum_id in seen_new_ids:
                raise ValueError(f'duplicate new spectrum ID: {spectrum_id}')
            seen_new_ids.add(spectrum_id)
            for peak in peaks:
                pid = peak.get('spectrum_id') or spectrum_id
                if pid in original_ids:
                    raise ValueError(f'Stage 4 panel overlaps a prior spectrum: {pid}')
                if pid in panel_owner and panel_owner[pid] != name:
                    raise ValueError(f'Stage 4 panel ID occurs in multiple images: {pid}')
                panel_owner[pid] = name
                rows.append({'spectrum_id': pid, 'mz': peak.get('mz'),
                             'relative_intensity': peak.get('relative_intensity'),
                             'classification': status, 'verified': True})
        qc.append({'image': name, 'spectrum_id': spectrum_id, 'status': status,
                   'reason': reason, 'source': 'stage4', 'peak_count': len(peaks) if status in ('A', 'B') else 0,
                   'score': item.get('score'), 'score_margin': item.get('score_margin'),
                   'hypotheses': item.get('hypotheses', []),
                   'elapsed_seconds': item.get('elapsed_seconds'),
                   'intensity_method': item.get('intensity_method', 'unavailable'),
                   'linearity': item.get('linearity', 'unknown'),
                   'baseline_confidence': item.get('baseline_confidence', 'unverified'),
                   'mass_calibration_confidence': item.get('mass_calibration_confidence', 'unverified'),
                   'panel_boundary_confidence': item.get('panel_boundary_confidence', 'unverified'),
                   'intensity_assumptions': item.get('intensity_assumptions', [item.get('linearity', 'unknown'), item.get('baseline_assumption', 'unknown')]),
                   'scale_evidence': item.get('scale_evidence', {}),
                   'warnings': item.get('warnings', [])})
    # Include manifest entries without a completed checkpoint as unresolved,
    # so an interrupted batch cannot look complete in the report.
    if manifest_path is not None:
        with Path(manifest_path).open(newline='', encoding='utf-8') as stream:
            for item in csv.DictReader(stream):
                name = item.get('image', '')
                if not name:
                    raise ValueError('manifest row missing image')
                if not any(q['image'] == name for q in qc):
                    qc.append({'image': name, 'spectrum_id': Path(name).stem,
                               'status': 'C', 'reason': 'not processed: Stage 4 checkpoint missing',
                               'source': 'pending', 'peak_count': 0})
    return rows, qc


def export_stage4(rows: list[dict], qc: list[dict], output_dir: Path) -> dict:
    """Export new combined and classified files without modifying prior results."""
    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f'output directory already exists: {output_dir}')
    # Existing exporter enforces private location, typed numeric values, exact
    # duplicate conflict detection, id validation and artifact-tool rendering.
    result = export_results(rows, qc, output_dir)
    result['csv'].rename(output_dir / 'combined_spectra.csv')
    result['xlsx'].rename(output_dir / 'combined_spectra.xlsx')
    for status, name in [('A', 'high_confidence_spectra.csv'), ('B', 'preliminary_spectra.csv')]:
        unique = {}
        for row in rows:
            if row.get('classification') != status or row.get('verified') is not True:
                continue
            key = (row['spectrum_id'], row['mz'])
            if key in unique and unique[key] != row['relative_intensity']:
                raise ValueError(f'conflicting duplicate peak: {key}')
            unique[key] = row['relative_intensity']
        with (output_dir / name).open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream); writer.writerow(HEADERS)
            writer.writerows([[sid, mz, unique[(sid, mz)]] for sid, mz in sorted(unique)])
    with (output_dir / 'unresolved_images.csv').open('w', newline='', encoding='utf-8') as stream:
        fields = ['image', 'spectrum_id', 'status', 'reason', 'score', 'score_margin']
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore')
        writer.writeheader(); writer.writerows(q for q in qc if q['status'] == 'C')
    for name in ('high_confidence_spectra.csv', 'preliminary_spectra.csv', 'unresolved_images.csv'):
        (output_dir / name).chmod(0o600)
    classifications = Counter(q['status'] for q in qc)
    summary = {'images_in_qc': len({q['image'] for q in qc}),
               'stage4_images_processed': sum(q.get('source') == 'stage4' for q in qc),
               'pending_missing_checkpoints': sum(q.get('source') == 'pending' for q in qc),
               'spectrum_panels_with_measurements': len({r['spectrum_id'] for r in rows}),
               'total_complete_peak_rows': len({(r['spectrum_id'], r['mz']) for r in rows}),
               'high_confidence_images': classifications['A'],
               'preliminary_images': classifications['B'],
               'unresolved_images': classifications['C'],
               'high_confidence_rows': sum(r['classification'] == 'A' for r in rows),
               'preliminary_rows': sum(r['classification'] == 'B' for r in rows),
               'unresolved_reasons': dict(Counter(str(q.get('reason') or 'unspecified') for q in qc if q['status'] == 'C')),
               'note': 'All measurements are experimental; confidence scores are not calibrated probabilities.'}
    (output_dir / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    (output_dir / 'report.html').write_text(
        '<!doctype html><meta charset="utf-8"><title>Stage 4 extraction report</title>'
        '<style>body{font:16px system-ui;max-width:900px;margin:3rem auto;line-height:1.5}'
        'pre{white-space:pre-wrap;background:#f4f5f6;padding:1rem}</style>'
        '<h1>Experimental spectrum extraction</h1><p>Scores are not calibrated probabilities. '
        'Measurements require review; unresolved images are not included in the peak table.</p><pre>'
        + html.escape(json.dumps(summary, indent=2)) + '</pre><ul>'
        + ''.join(f'<li><a href="{f}">{f}</a></li>' for f in (
            'combined_spectra.xlsx', 'combined_spectra.csv', 'high_confidence_spectra.csv',
            'preliminary_spectra.csv', 'unresolved_images.csv', 'quality_control.xlsx'))
        + '</ul>', encoding='utf-8')
    return {'directory': output_dir, 'summary': summary}
