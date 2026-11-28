"""Write private, local reports from completed matching checkpoints."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from contextlib import ExitStack
import csv
import hashlib
from html import escape
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any


BEST_COLUMNS = ('Spectrum ID', 'SMILES', 'Similarity (%)')
CANDIDATE_COLUMNS = (
    'Spectrum ID', 'SMILES', 'Reference spectrum identifier',
    'Three-peak similarity (%)', 'Five-peak similarity (%)',
    'Ten-peak similarity (%)', 'Fifteen-peak similarity (%)',
    'Additional stage similarities (%)', 'Full-spectrum cosine similarity (%)',
    'Final full-spectrum similarity (%)', 'Number of matched peaks',
    'Reference coverage (%)', 'Experimental coverage (%)',
    'Explained experimental intensity (%)', 'Mean mass error (m/z)',
    'Precursor compatibility', 'Confidence category', 'Final rank', 'Elimination stage',
    'Reference peak count', 'Experimental peak count', 'Maximum mass error (m/z)',
    'Intensity-weighted reference coverage (%)', 'Mass alignment (%)',
    'Metadata agreement', 'Experimental extraction quality', 'Alternative reference records',
    'Reference association issues',
    'Unadjusted score (%)', 'Evidence-adjusted score (%)', 'Evidence multiplier',
    'Intensity power alpha', 'Scoring model', 'Absolute tolerance (m/z)', 'Tolerance (ppm)',
    'Bidirectional intensity-weighted coverage (%)', 'Experimental positive-intensity peak count',
    'Sparse experimental spectrum', 'Mean signed mass error (m/z)', 'Median signed mass error (m/z)',
    'Mean signed mass error (ppm)', 'Median signed mass error (ppm)', 'Stage score components',
)
HISTORY_COLUMNS = (
    'Spectrum ID', 'Stage', 'Retained count', 'Retained candidates',
    'Eliminated candidates', 'Additional candidates retained near cutoff',
    'Scores and score gaps',
)
STATUS_COLUMNS = (
    'Spectrum ID', 'Confidence category', 'Best candidate SMILES',
    'Best final score (%)', 'Second candidate SMILES', 'Second final score (%)',
    'Final score gap (percentage points)', 'Experimental extraction quality', 'Limited experimental information', 'Notes',
    'Best unadjusted score (%)', 'Best evidence-adjusted score (%)',
    'Second unadjusted score (%)', 'Second evidence-adjusted score (%)', 'Scoring settings',
)
PREDICTION_COLUMNS = (
    'Spectrum ID', 'Candidate SMILES', 'Final ranking score (%)', 'Unadjusted score (%)',
    'Evidence-adjusted score (%)', 'Number of matched peaks', 'Confidence category', 'Decision reason',
    'Reference spectrum identifier', 'Evidence multiplier', 'Sparse experimental spectrum',
    'Reference coverage (%)', 'Experimental coverage (%)', 'Full-spectrum cosine similarity (%)',
)
MASS_ERROR_COLUMNS = (
    'Spectrum ID', 'SMILES', 'Reference spectrum identifier', 'Final rank', 'Reference peak index',
    'Experimental peak index', 'Reference m/z', 'Experimental m/z', 'Reference intensity',
    'Experimental intensity', 'Signed error (m/z)', 'Absolute error (m/z)', 'Signed error (ppm)',
    'Mass tolerance (m/z)',
)
_MEASURED_CATEGORIES = {'Strong candidate', 'Preliminary candidate'}


def _json(value: Any) -> str | None:
    return json.dumps(value, ensure_ascii=False, allow_nan=False) if value is not None else None


def _csv_value(value: Any) -> Any:
    # Text imported by spreadsheet software must not become a formula. Numeric
    # values keep their numeric representation, including negative numbers.
    if isinstance(value, str) and value.lstrip().startswith(('=', '+', '-', '@')):
        return "'" + value
    return value


def _percent(value: float | None) -> float | None:
    return 100 * value if value is not None else None


def _mapping(value: Any) -> Mapping[str, Any]:
    return value if isinstance(value, Mapping) else {}


def _matched_peak_errors(result: Mapping[str, Any], candidate: Mapping[str, Any]) -> Iterable[tuple[Any, ...]]:
    """Emit individual final alignments, using peak positions in legacy results."""
    metrics = _mapping(candidate.get('final'))
    reference = candidate.get('reference_peaks') or ()
    experimental = result.get('experimental_peaks') or ()
    if 'mass_errors' in metrics:
        errors = metrics['mass_errors']
    else:
        # Original checkpoints store indexed pairs only.
        errors = ({'reference_index': i, 'experimental_index': j, 'reference_mz': reference[i][0],
                   'experimental_mz': experimental[j][0],
                   'signed_error_mz': experimental[j][0] - reference[i][0],
                   'absolute_error_mz': abs(experimental[j][0] - reference[i][0]),
                   'signed_error_ppm': (experimental[j][0] - reference[i][0]) / reference[i][0] * 1e6}
                  for i, j in metrics.get('pairs', ())
                  if 0 <= i < len(reference) and 0 <= j < len(experimental))
    for error in errors:
        i, j = error['reference_index'], error['experimental_index']
        yield (
            result['spectrum_id'], candidate.get('smiles'), candidate.get('reference_id'), candidate.get('rank'),
            i, j, error['reference_mz'], error['experimental_mz'],
            reference[i][1] if 0 <= i < len(reference) else None,
            experimental[j][1] if 0 <= j < len(experimental) else None,
            error['signed_error_mz'], error['absolute_error_mz'], error.get('signed_error_ppm'),
            error.get('tolerance_mz'),
        )


def _candidate_row(result: Mapping[str, Any], candidate: Mapping[str, Any]) -> tuple[Any, ...]:
    metrics = _mapping(candidate.get('final'))
    scores = {str(stage): score for stage, score in _mapping(candidate.get('stage_scores')).items()}
    extra = {stage: score for stage, score in scores.items() if stage not in {'3', '5', '10', '15'}}
    metadata = _mapping(candidate.get('metadata'))
    precursor = _mapping(metadata.get('fields')).get('precursor_mz')
    if precursor is None:
        precursor = metadata.get('precursor_mz', metadata.get('precursor'))
    category = result['category'] if candidate.get('rank') == 1 else (
        'Ranked alternative' if candidate.get('rank') else 'Unresolved')
    return (
        result['spectrum_id'], candidate.get('smiles'), candidate.get('reference_id'),
        scores.get('3'), scores.get('5'), scores.get('10'), scores.get('15'),
        _json(extra) if extra else None, _percent(metrics.get('cosine')), metrics.get('score'),
        metrics.get('matched_peaks'), _percent(metrics.get('reference_coverage')),
        _percent(metrics.get('experimental_coverage')),
        _percent(metrics.get('explained_experimental_intensity')), metrics.get('mean_mass_error'),
        _json(precursor), category,
        candidate.get('rank'), candidate.get('eliminated_stage'),
        metrics.get('reference_peaks_count'), metrics.get('experimental_peaks_count'),
        metrics.get('max_mass_error'), _percent(metrics.get('weighted_reference_coverage')),
        _percent(metrics.get('mass_alignment')), _json(metadata) if metadata else None,
        _json(result.get('extraction_quality')), _json(candidate.get('alternatives')),
        _json(candidate.get('association_issues')),
        metrics.get('unadjusted_score'), metrics.get('evidence_adjusted_score'), metrics.get('evidence_factor'),
        metrics.get('alpha'), metrics.get('model'), metrics.get('absolute_tolerance_mz'),
        metrics.get('tolerance_ppm'), _percent(metrics.get('weighted_coverage')),
        metrics.get('positive_experimental_peaks'), metrics.get('sparse_experimental'),
        metrics.get('mean_signed_mass_error'), metrics.get('median_signed_mass_error'),
        metrics.get('mean_signed_mass_error_ppm'), metrics.get('median_signed_mass_error_ppm'),
        _json(candidate.get('stage_evidence')),
    )


def _prediction_row(result: Mapping[str, Any]) -> tuple[Any, ...]:
    candidate = _mapping(result.get('best'))
    metrics = _mapping(candidate.get('final'))
    reason = result.get('notes') or result.get('reason')
    return (
        result['spectrum_id'], candidate.get('smiles'), metrics.get('score'), metrics.get('unadjusted_score'),
        metrics.get('evidence_adjusted_score'), metrics.get('matched_peaks'), result['category'],
        reason if isinstance(reason, str) else _json(reason), candidate.get('reference_id'),
        metrics.get('evidence_factor'), metrics.get('sparse_experimental'),
        _percent(metrics.get('reference_coverage')), _percent(metrics.get('experimental_coverage')),
        _percent(metrics.get('cosine')),
    )


def _format(value: Any) -> str:
    if value is None:
        return '—'
    if isinstance(value, float):
        return f'{value:.6g}'
    return escape(str(value))


def _html_table(headers: Sequence[str], rows: Iterable[Sequence[Any]]) -> str:
    head = ''.join(f'<th scope="col">{escape(header)}</th>' for header in headers)
    body = ''.join('<tr>' + ''.join(f'<td>{_format(cell)}</td>' for cell in row) + '</tr>' for row in rows)
    return f'<div class="table"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def _stick_plot(experimental: Sequence[Sequence[float]], reference: Sequence[Sequence[float]] = (),
                pairs: Sequence[Sequence[int]] = ()) -> str:
    """Draw a local vector plot from numerical peaks with a shared m/z axis."""
    if not experimental:
        return '<p>Experimental peaks unavailable.</p>'
    masses = [mz for mz, _ in experimental] + [mz for mz, _ in reference]
    low, high = min(masses), max(masses)
    pad = max(0.5, 0.03 * (high - low))
    low, high = max(0.0, low - pad), high + pad
    origin = 145 if reference else 235
    label = 'Reference and experimental mirror' if reference else 'Experimental stick spectrum'
    parts = [f'<svg role="img" aria-label="{label}" viewBox="0 0 900 300" '
             'xmlns="http://www.w3.org/2000/svg"><rect width="900" height="300" fill="#fff"/>',
             f'<path d="M62 16 V255 M62 {origin} H870" fill="none" stroke="#334155"/>']

    def xpos(mz: float) -> float:
        return 62 + 808 * (mz - low) / (high - low)

    for tick in range(7):
        mass = low + (high - low) * tick / 6
        x = xpos(mass)
        parts.append(f'<path d="M{x:.2f} {origin - 4} v8" stroke="#334155"/>'
                     f'<text x="{x:.2f}" y="274" text-anchor="middle">{mass:.4g}</text>')

    def sticks(peaks: Sequence[Sequence[float]], matched: set[int], direction: int, color: str, span: int) -> None:
        max_intensity = max((intensity for _, intensity in peaks), default=0.0)
        if max_intensity == 0:
            return
        for index, (mass, intensity) in enumerate(peaks):
            x = xpos(mass)
            y = origin + direction * span * (intensity / max_intensity)
            stroke = '#1d4ed8' if index in matched else color
            parts.append(f'<line x1="{x:.2f}" y1="{origin}" x2="{x:.2f}" y2="{y:.2f}" '
                         f'stroke="{stroke}" stroke-width="1.7">'
                         f'<title>m/z {mass:.8g}, input intensity {intensity:.8g}</title></line>')

    if reference:
        sticks(reference, {i for i, _ in pairs}, -1, '#b45309', 110)
        sticks(experimental, {j for _, j in pairs}, 1, '#64748b', 110)
        parts += ['<text x="860" y="22" text-anchor="end">Reference ↑</text>',
                  '<text x="860" y="251" text-anchor="end">Experimental ↓</text>']
    else:
        sticks(experimental, set(), -1, '#64748b', 198)
    parts.append('<text x="465" y="296" text-anchor="middle">m/z</text></svg>')
    return ''.join(parts)


_CSS = (
    'body{font:16px/1.55 system-ui,sans-serif;color:#182535;max-width:1100px;'
    'margin:2.5rem auto;padding:0 1rem;background:#f8fafc}h1,h2{line-height:1.15}'
    'a{color:#1d4ed8}svg{width:100%;height:auto;font:12px system-ui,sans-serif}'
    '.table{overflow-x:auto}table{border-collapse:collapse;width:100%;background:white}'
    'th,td{padding:.35rem .65rem;text-align:left;border:1px solid #e2e8f0;vertical-align:top}'
    'th{background:#eef2ff}code{overflow-wrap:anywhere}figure{margin:1rem 0}'
)


def _page(title: str, body: str) -> str:
    title = escape(title)
    return (f'<!doctype html><html lang="en"><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">'
            f'<title>{title}</title><style>{_CSS}</style><main><h1>{title}</h1>{body}</main></html>')


def _candidate_plot(candidate: Mapping[str, Any], experimental: Sequence[Sequence[float]]) -> str:
    reference = candidate.get('reference_peaks') or ()
    metrics = _mapping(candidate.get('final'))
    if not reference or not experimental or not metrics:
        return '<p>Full spectrum unavailable.</p>'
    pairs = metrics.get('pairs') or ()
    if any(not (0 <= i < len(reference) and 0 <= j < len(experimental)) for i, j in pairs):
        return '<p>Peak alignment coordinates are unavailable for this comparison.</p>'
    rows = []
    for i, j in pairs:
        reference_mz, experimental_mz = reference[i][0], experimental[j][0]
        signed = experimental_mz - reference_mz
        rows.append((reference_mz, experimental_mz, reference[i][1], experimental[j][1],
                     signed, abs(signed), 1e6 * signed / reference_mz))
    ref_seen, exp_seen = {i for i, _ in pairs}, {j for _, j in pairs}
    rows += [(mz, None, intensity, None, None, None, None)
             for i, (mz, intensity) in enumerate(reference) if i not in ref_seen]
    rows += [(None, mz, None, intensity, None, None, None)
             for j, (mz, intensity) in enumerate(experimental) if j not in exp_seen]
    breakdown = _html_table(('Metric', 'Value'), (
        ('Final ranking score (%)', metrics.get('score')),
        ('Unadjusted score (%)', metrics.get('unadjusted_score')),
        ('Evidence-adjusted score (%)', metrics.get('evidence_adjusted_score')),
        ('Evidence multiplier', metrics.get('evidence_factor')),
        ('Full-spectrum cosine (%)', _percent(metrics.get('cosine'))),
        ('Experimental peak coverage (%)', _percent(metrics.get('experimental_coverage'))),
        ('Reference peak coverage (%)', _percent(metrics.get('reference_coverage'))),
        ('Intensity-weighted reference coverage (%)', _percent(metrics.get('weighted_reference_coverage'))),
        ('Bidirectional intensity-weighted coverage (%)', _percent(metrics.get('weighted_coverage'))),
        ('Explained experimental intensity (%)', _percent(metrics.get('explained_experimental_intensity'))),
        ('Mean mass alignment (%)', _percent(metrics.get('mass_alignment'))),
        ('Mean signed mass error (m/z)', metrics.get('mean_signed_mass_error')),
        ('Median signed mass error (ppm)', metrics.get('median_signed_mass_error_ppm')),
        ('Absolute tolerance (m/z)', metrics.get('absolute_tolerance_mz')),
        ('Tolerance (ppm)', metrics.get('tolerance_ppm')),
        ('Intensity power alpha', metrics.get('alpha')),
        ('Matched peaks', metrics.get('matched_peaks')),
    ))
    return ('<figure>' + _stick_plot(experimental, reference, pairs) +
            '<figcaption>Blue sticks indicate peak pairs. Each side is scaled to its own highest intensity for display.</figcaption></figure>'
            + breakdown + '<details><summary>Matched and unmatched fragment peaks</summary>'
            + _html_table(('Reference m/z', 'Experimental m/z', 'Reference intensity', 'Experimental intensity',
                           'Signed error (experimental − reference)', 'Absolute error (m/z)', 'Signed error (ppm)'), rows)
            + '</details>')


def _spectrum_page(result: Mapping[str, Any]) -> str:
    experimental = result.get('experimental_peaks') or ()
    body = ['<p><a href="index.html">All spectra</a></p>',
            f'<p><strong>{_format(result["category"])}</strong> · Heuristic ranking. '
            'Scores express spectral similarity and match evidence.</p>',
            '<h2>Reconstructed experimental spectrum</h2>', _stick_plot(experimental),
            '<h2>Initial reference candidates</h2>']
    notes = result.get('notes') or result.get('reason')
    if notes:
        body.insert(2, f'<p>{_format(notes)}</p>')
    if result.get('limited_experimental_information'):
        body.insert(2, '<p>Few positive-intensity experimental peaks were available for this comparison.</p>')
    if result.get('score_gap') is not None:
        body.insert(2, f'<p>Final score gap {_format(result["score_gap"])} percentage points</p>')
    candidates = result.get('candidates') or ()
    ranked = sorted(candidates, key=lambda c: -float(_mapping(c.get('stage_scores')).get('3') or 0))
    body.append(_html_table(('SMILES', 'Reference', 'Three-peak score (%)', 'Full score (%)', 'Elimination stage'),
                ((c.get('smiles'), c.get('reference_id'), _mapping(c.get('stage_scores')).get('3'),
                  _mapping(c.get('final')).get('score'), c.get('eliminated_stage')) for c in ranked)))
    body.extend(['<h2>Progressive candidate history</h2>', _html_table(
        ('Stage', 'Retained', 'Eliminated', 'Retained near cutoff'),
        ((e.get('stage'), ', '.join(e.get('retained') or ()), ', '.join(e.get('eliminated') or ()),
          ', '.join(e.get('extras') or ())) for e in result.get('history') or ()))])
    for key, label in (('best', 'Best candidate'), ('second', 'Second candidate')):
        candidate = _mapping(result.get(key))
        if candidate:
            body.append(f'<h2>{label}</h2><p><code>{_format(candidate.get("smiles"))}</code></p>')
            body.append(_candidate_plot(candidate, experimental))
    return _page(f'Spectrum {result["spectrum_id"]}', ''.join(body))


def _write_text(path: Path, text: str) -> None:
    path.write_text(text, encoding='utf-8')
    path.chmod(0o600)


def _write_workbook(path: Path, rows: Iterable[Sequence[Any]], count: int) -> None:
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font, PatternFill

    workbook = Workbook(write_only=True)
    sheet = workbook.create_sheet('Best candidates')
    sheet.freeze_panes = 'A2'
    sheet.auto_filter.ref = f'A1:C{count + 1}'
    for column, width in zip('ABC', (20, 70, 20)):
        sheet.column_dimensions[column].width = width
    header_cells = [WriteOnlyCell(sheet, value=column) for column in BEST_COLUMNS]
    for cell in header_cells:
        cell.font = Font(bold=True, color='FFFFFF')
        cell.fill = PatternFill('solid', fgColor='1E3A5F')
    sheet.append(header_cells)
    for identifier, smiles, score in rows:
        id_cell = WriteOnlyCell(sheet, value=identifier)
        id_cell.data_type = 's'
        id_cell.number_format = '@'
        smiles_cell = WriteOnlyCell(sheet, value=smiles)
        if smiles is not None:
            smiles_cell.data_type = 's'
        score_cell = WriteOnlyCell(sheet, value=score)
        score_cell.number_format = '0.0000'
        sheet.append((id_cell, smiles_cell, score_cell))
    workbook.save(path)


def export_reports(results: Iterable[Mapping[str, Any]], output_dir: Path, *,
                   html_report: bool = False) -> dict[str, Path]:
    """Stream result dictionaries into local CSV/XLSX and optional HTML reports.

    The caller supplies a private, owned run directory. Results must have unique
    string IDs. Tables are written from scratch into a staging directory before
    replacing the corresponding run files, which makes resume idempotent.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    columns = {'best_molecular_matches.csv': BEST_COLUMNS, 'candidate_rankings.csv': CANDIDATE_COLUMNS,
               'progressive_matching_history.csv': HISTORY_COLUMNS, 'spectrum_status.csv': STATUS_COLUMNS,
               'top_ranked_predictions.csv': PREDICTION_COLUMNS, 'peak_match_errors.csv': MASS_ERROR_COLUMNS}
    seen: set[str] = set()
    page_rows = []
    paths = {name: output_dir / name for name in (*columns, 'best_molecular_matches.xlsx')}

    with TemporaryDirectory(prefix='.progressive-report-', dir=output_dir) as temp, ExitStack() as stack:
        stage = Path(temp)
        writers = {}
        for name, header in columns.items():
            file = stack.enter_context((stage / name).open('w', newline='', encoding='utf-8'))
            writer = csv.writer(file)
            writer.writerow(header)
            writers[name] = writer
        # Stage literal values separately. The CSV may need formula escaping,
        # while Excel can store typed text safely without changing it.
        workbook_rows = stage / 'workbook_rows.jsonl'
        typed_rows = stack.enter_context(workbook_rows.open('w', encoding='utf-8'))

        def csv_row(name: str, values: Sequence[Any]) -> None:
            if len(values) != len(columns[name]):
                raise ValueError(f'Unexpected number of columns in {name}')
            writers[name].writerow(_csv_value(value) for value in values)

        for result in results:
            identifier = result['spectrum_id']
            if not isinstance(identifier, str) or not identifier or identifier in seen:
                raise ValueError(f'Expected a unique nonempty string spectrum ID, got {identifier!r}')
            seen.add(identifier)
            category = result['category']
            best, second = _mapping(result.get('best')), _mapping(result.get('second'))
            best_metrics, second_metrics = _mapping(best.get('final')), _mapping(second.get('final'))
            score = best_metrics.get('score')
            supports_candidate = category in _MEASURED_CATEGORIES and score is not None and bool(best.get('smiles'))
            row = (identifier, best.get('smiles') if supports_candidate else None, score if supports_candidate else None)
            csv_row('best_molecular_matches.csv', row)
            typed_rows.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + '\n')

            csv_row('spectrum_status.csv', (identifier, category, best.get('smiles'), score,
                    second.get('smiles'), second_metrics.get('score'), result.get('score_gap'),
                    _json(result.get('extraction_quality')), result.get('limited_experimental_information'),
                    _json(result.get('notes') or result.get('reason')), best_metrics.get('unadjusted_score'),
                    best_metrics.get('evidence_adjusted_score'), second_metrics.get('unadjusted_score'),
                    second_metrics.get('evidence_adjusted_score'), _json(result.get('scoring'))))
            csv_row('top_ranked_predictions.csv', _prediction_row(result))
            for candidate in result.get('candidates') or ():
                csv_row('candidate_rankings.csv', _candidate_row(result, candidate))
                for error in _matched_peak_errors(result, candidate):
                    csv_row('peak_match_errors.csv', error)
            for event in result.get('history') or ():
                retained = event.get('retained') or ()
                csv_row('progressive_matching_history.csv', (identifier, event.get('stage'), len(retained),
                        _json(retained), _json(event.get('eliminated')), _json(event.get('extras')), _json(event.get('scores'))))
            if html_report:
                filename = hashlib.sha256(identifier.encode()).hexdigest() + '.html'
                html_stage = stage / 'diagnostics'
                html_stage.mkdir(exist_ok=True, mode=0o700)
                _write_text(html_stage / filename, _spectrum_page(result))
                page_rows.append(f'<li><a href="{filename}">{escape(identifier)}</a> — {escape(category)}</li>')

        stack.close()
        with workbook_rows.open(encoding='utf-8') as rows:
            _write_workbook(stage / 'best_molecular_matches.xlsx', map(json.loads, rows), len(seen))
        for name, destination in paths.items():
            (stage / name).chmod(0o600)
            os.replace(stage / name, destination)
        if html_report:
            destination = output_dir / 'diagnostics'
            destination.mkdir(exist_ok=True, mode=0o700)
            html_stage = stage / 'diagnostics'
            html_stage.mkdir(exist_ok=True, mode=0o700)
            _write_text(html_stage / 'index.html', _page('Progressive matching diagnostics', '<ul>' + ''.join(page_rows) + '</ul>'))
            for page in html_stage.iterdir():
                os.replace(page, destination / page.name)
            paths['diagnostics'] = destination / 'index.html'
    return paths
