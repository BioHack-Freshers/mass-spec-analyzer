"""Export experimental mass-spectrum measurements into private Stage 3 reports.

Records must carry an explicit classification, with independently evaluated
geometric evidence. Classification is not inferred by this exporter. A high
confidence result is an experimental estimate, not ground-truth validation.
"""
from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Iterable
import html
import json

from biohack.danylo.spreadsheet_export import export_results


def collect_stage3_records(directories: Iterable[Path]) -> tuple[list[dict], list[dict]]:
    """Load per-image Stage 3 JSON records while preserving failure evidence.

    Only rows explicitly classified preliminary or high within an image record
    with matching success status are eligible. An absent or unresolved status
    never enters the peak tables. Duplicate image records across input
    directories are rejected so that reruns cannot silently double count.
    """
    records, qc = [], []
    seen = set()
    for directory in directories:
        for path in sorted(Path(directory).glob('*.json')):
            obj = json.loads(path.read_text(encoding='utf-8'))
            image = obj.get('image')
            if not isinstance(image, str) or not image:
                raise ValueError(f'missing image name in {path}')
            if image in seen:
                raise ValueError(f'duplicate image record: {image}')
            seen.add(image)
            status = obj.get('status', 'unresolved')
            identifier = obj.get('spectrum_id', Path(image).stem)
            peaks = obj.get('peaks') or []
            for peak in peaks:
                confidence = peak.get('confidence', status)
                if status not in ('high', 'preliminary') or confidence not in ('high', 'preliminary'):
                    continue
                records.append({'spectrum_id': peak.get('spectrum_id', identifier),
                                'mz': peak.get('mz'),
                                'relative_intensity': peak.get('relative_intensity'),
                                'classification': confidence, 'accepted': True})
            qc.append({'image': image, 'spectrum_id': identifier, 'status': status,
                       'reason': obj.get('reason', ''), 'peak_count': len(peaks),
                       'diagnostics': obj.get('diagnostics', {})})
    return records, qc


def export_stage3(records: Iterable[dict], qc_records: Iterable[dict],
                  output_dir: Path) -> dict:
    """Write separate high and preliminary datasets plus one QC report.

    Inputs contain spectrum_id, mz, relative_intensity and classification
    (high or preliminary). A row additionally needs accepted=True, indicating
    it passed the caller's geometric checks. Unresolved rows belong to the QC
    data, and are never implicitly converted into measurements. Rejected and
    incomplete rows cannot enter either spreadsheet. All generated content is
    private under cache/ or outputs/ and existing report directories are not
    overwritten. m/z and intensity must be numeric; identifiers remain strings.
    """
    output_dir = Path(output_dir).resolve()
    private_roots = [(Path.cwd() / p).resolve() for p in ('cache', 'outputs')]
    if not any(root in output_dir.parents for root in private_roots):
        raise ValueError('output directory must be inside cache/ or outputs/')
    if output_dir.exists():
        raise FileExistsError(f'output directory already exists: {output_dir}')
    records = list(records)
    qc_records = list(qc_records)
    selected = {'high': [], 'preliminary': []}
    for record in records:
        status = record.get('classification')
        if status not in ('high', 'preliminary'):
            if record.get('accepted'):
                raise ValueError('accepted records require a high or preliminary classification')
            continue
        if record.get('accepted') is True:
            selected[status].append({**record, 'verified': True})
    output_dir.mkdir(parents=True, mode=0o700)
    high = export_results(selected['high'], qc_records, output_dir / 'high_confidence')
    preliminary = export_results(selected['preliminary'], qc_records, output_dir / 'preliminary')
    classes = Counter(str(r.get('status', 'unspecified')) for r in qc_records)
    summary = {'high_confidence_rows': len(selected['high']),
               'preliminary_rows': len(selected['preliminary']),
               'qc_status_counts': dict(classes),
               'unresolved_reasons': dict(Counter(str(r.get('reason') or 'unspecified')
                                                  for r in qc_records
                                                  if r.get('status') == 'unresolved')),
               'method_note': 'Experimental measurements; confidence does not imply independent ground-truth validation.'}
    (output_dir / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    (output_dir / 'report.html').write_text(
        '<!doctype html><meta charset="utf-8"><title>Stage 3 results</title>'
        '<style>body{font:16px system-ui;max-width:900px;margin:3rem auto;line-height:1.5}'
        'pre{white-space:pre-wrap;background:#f4f5f6;padding:1rem}</style>'
        '<h1>Stage 3 experimental measurements</h1>'
        '<p>Confidence categories describe algorithmic evidence and do not establish independent ground truth. '
        'Unresolved measurements are omitted from peak tables and recorded in quality control.</p>'
        '<pre>' + html.escape(json.dumps(summary, indent=2)) + '</pre>'
        '<ul><li><a href="high_confidence/spectrum_peaks.xlsx">High-confidence Excel</a> '
        '(<a href="high_confidence/spectrum_peaks.csv">CSV</a>)</li>'
        '<li><a href="preliminary/spectrum_peaks.xlsx">Preliminary Excel</a> '
        '(<a href="preliminary/spectrum_peaks.csv">CSV</a>)</li>'
        '<li><a href="high_confidence/quality_control.xlsx">Quality control and unresolved records</a></li></ul>',
        encoding='utf-8')
    return {'high': high, 'preliminary': preliminary,
            'qc': high['qc_xlsx'], 'report': output_dir / 'report.html', 'summary': summary}
