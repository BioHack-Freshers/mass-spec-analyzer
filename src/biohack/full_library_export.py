"""Export private screening candidates and explicitly unresolved spectra.

No chemical identity is accepted by default. Callers may provide independently
reviewed assignments by spectrum ID; the detailed table always contains the
screening candidates and is not an identification claim.
"""
from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Mapping

BEST = ['Spectrum ID', 'SMILES', 'Similarity (%)']
DETAIL = ['Spectrum ID', 'SMILES', 'Similarity (%)', 'Matched peaks',
          'Mass alignment (%)', 'Intensity similarity (%)', 'Mean m/z error', 'Rank']
EVIDENCE = ['Spectrum ID', 'SMILES', 'Reference row', 'Matched peaks', 'Peak coverage',
            'Mass alignment', 'Intensity similarity', 'Explained experimental intensity',
            'Mean m/z error', 'Reference peaks', 'Matched pairs', 'Tolerance (m/z)']


def _valid_number(value, *, minimum=None, maximum=None):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError('matching scores must be finite numeric values')
    if minimum is not None and value < minimum or maximum is not None and value > maximum:
        raise ValueError('matching score outside expected range')
    return value


def build_tables(result: dict, *, tolerance: str = '0.1', accepted: Mapping[str, str] | None = None) -> dict:
    """Build exact-format tables from screening data with explicit review decisions.

    `accepted` maps independently reviewed spectrum IDs to selected exact
    SMILES. Without it all matches are preliminary and unresolved. The top 10
    candidates are retained even if the corresponding ID is unresolved.
    """
    tolerance = str(tolerance)
    try:
        groups = result['tolerances'][tolerance]
    except KeyError:
        raise ValueError(f'screening does not contain tolerance {tolerance}') from None
    accepted = dict(accepted or {})
    if not isinstance(groups, dict):
        raise ValueError('expected tolerance mapping of spectrum IDs to candidates')
    best, detail, unresolved, evidence = [], [], [], []
    for identifier, candidates in sorted(groups.items()):
        if not isinstance(identifier, str) or not re.fullmatch(r'\d+[a-z]?', identifier):
            raise ValueError(f'invalid spectrum ID {identifier!r}')
        if not isinstance(candidates, list) or len(candidates) > 10:
            raise ValueError('each spectrum must have at most 10 candidates')
        seen = set()
        selected = accepted.pop(identifier, None)
        accepted_candidate = None
        for rank, candidate in enumerate(candidates, 1):
            smiles = candidate.get('smiles')
            if not isinstance(smiles, str) or not smiles or smiles in seen:
                raise ValueError('candidate SMILES must be nonempty and unique per spectrum')
            seen.add(smiles)
            score = _valid_number(candidate.get('similarity_percent'), minimum=0, maximum=100)
            count = _valid_number(candidate.get('matched_peaks'), minimum=1, maximum=3)
            if count != int(count): raise ValueError('matched peaks must be an integer')
            mass = _valid_number(candidate.get('mass_accuracy'), minimum=0, maximum=1)
            cosine = _valid_number(candidate.get('intensity_similarity'), minimum=0, maximum=1)
            mean_error = candidate.get('mean_absolute_mass_error')
            if mean_error is not None: _valid_number(mean_error, minimum=0)
            if rank > 1 and score > candidates[rank-2]['similarity_percent']:
                raise ValueError('candidates must be ordered by descending similarity')
            detail.append([identifier, smiles, score, int(count), mass * 100, cosine * 100, mean_error, rank])
            evidence.append([identifier, smiles, candidate.get('reference_row'), int(count),
                             candidate.get('coverage'), mass, cosine,
                             candidate.get('explained_experimental_intensity'), mean_error,
                             json.dumps(candidate.get('reference_peaks', [])),
                             json.dumps(candidate.get('matches', [])), float(tolerance)])
            if smiles == selected:
                accepted_candidate = candidate
        if selected is not None and accepted_candidate is None:
            raise ValueError(f'reviewed structure for {identifier} not in candidate list')
        if accepted_candidate is not None:
            best.append([identifier, selected, accepted_candidate['similarity_percent']])
        else:
            # Blank structure and score make unresolved status explicit without
            # adding columns to the requested primary table.
            best.append([identifier, '', None])
            reason = ('no peaks match screening tolerance' if not candidates else
                      'screening candidate not independently verified')
            unresolved.append([identifier, reason,
                               candidates[0]['similarity_percent'] if candidates else None,
                               candidates[0]['matched_peaks'] if candidates else 0])
    if accepted:
        raise ValueError('reviewed spectrum ID absent from screening results')
    return {'best': best, 'detail': detail, 'unresolved': unresolved, 'evidence': evidence}


def export_matching(result: dict, output_dir: Path, *, tolerance: str = '0.1',
                    accepted: Mapping[str, str] | None = None) -> dict[str, Path]:
    """Write private CSVs and two typed XLSX files, without overwriting."""
    destination = Path(output_dir).resolve()
    roots = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs')]
    if not any(root in destination.parents for root in roots):
        raise ValueError('output must be inside local cache/ or outputs/')
    if destination.exists(): raise FileExistsError(f'output directory exists: {destination}')
    data = build_tables(result, tolerance=tolerance, accepted=accepted)
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill
    destination.mkdir(parents=True, mode=0o700)
    for filename, header, rows in [
        ('best_molecular_matches.csv', BEST, data['best']),
        ('detailed_molecular_matches.csv', DETAIL, data['detail']),
        ('unresolved_spectra.csv', ['Spectrum ID', 'Reason', 'Top screening score (%)', 'Matched peaks'], data['unresolved']),
        ('candidate_evidence.csv', EVIDENCE, data['evidence']),
    ]:
        path = destination / filename
        with path.open('x', newline='', encoding='utf-8') as stream:
            writer=csv.writer(stream); writer.writerow(header); writer.writerows(rows)
        os.chmod(path, 0o600)
    for filename, header, rows in [
        ('best_molecular_matches.xlsx', BEST, data['best']),
        ('detailed_molecular_matches.xlsx', DETAIL, data['detail']),
    ]:
        workbook=Workbook(); sheet=workbook.active; sheet.title='Matches'
        sheet.append(header)
        for cell in sheet[1]:
            cell.font=Font(bold=True,color='FFFFFF'); cell.fill=PatternFill('solid',fgColor='1F4E78')
        for row in rows:
            sheet.append(row)
            sheet.cell(sheet.max_row,1).number_format='@'
        sheet.freeze_panes='A2'; sheet.auto_filter.ref=sheet.dimensions
        sheet.column_dimensions['A'].width=17;sheet.column_dimensions['B'].width=52
        for column in 'CDEFGH': sheet.column_dimensions[column].width=20
        path=destination/filename;workbook.save(path);os.chmod(path,0o600)
    names=('best_molecular_matches.csv','best_molecular_matches.xlsx',
           'detailed_molecular_matches.csv','detailed_molecular_matches.xlsx',
           'unresolved_spectra.csv','candidate_evidence.csv')
    return {name:destination/name for name in names}
