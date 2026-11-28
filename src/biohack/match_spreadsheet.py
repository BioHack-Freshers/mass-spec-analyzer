"""Export a private single-reference ranking workbook with typed scores and IDs.

Similarity (%) is on the 0–100 scale. Mass accuracy and intensity similarity
are unitless, 0–1 scores. Spectrum IDs and SMILES remain literal text.
"""
from __future__ import annotations
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Iterable

HEADERS = ['Spectrum ID', 'SMILES', 'Similarity (%)', 'Matched peaks',
           'Mass accuracy', 'Intensity similarity', 'Rank']


def export_ranked_workbook(rows: Iterable[dict], output_path: Path) -> Path:
    """Export ranked records to a new XLSX in local cache/ or outputs/."""
    destination = Path(output_path).resolve()
    roots = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs')]
    if not any(root in destination.parents for root in roots):
        raise ValueError('output must be inside local cache/ or outputs/')
    if destination.suffix.lower() != '.xlsx':
        raise ValueError('output must be an .xlsx file')
    if destination.exists():
        raise FileExistsError(f'output already exists: {destination}')
    data = []
    for row in rows:
        if not all(key in row for key in HEADERS):
            raise ValueError('row lacks a required ranking column')
        spectrum, smiles = row['Spectrum ID'], row['SMILES']
        if not isinstance(spectrum, str) or not spectrum or not isinstance(smiles, str) or not smiles:
            raise ValueError('spectrum ID and SMILES must be nonempty strings')
        numbers = [row[x] for x in HEADERS[2:]]
        if any(isinstance(n, bool) or not isinstance(n, (int, float)) or not math.isfinite(n) for n in numbers):
            raise ValueError('scores, matched count and rank must be finite numbers')
        similarity, matched, mass, intensity, rank = numbers
        if not (0 <= similarity <= 100 and 0 <= matched <= 3 and matched == int(matched)
                and 0 <= mass <= 1 and 0 <= intensity <= 1 and rank >= 1 and rank == int(rank)):
            raise ValueError('ranking value is outside the expected range')
        data.append([row[h] for h in HEADERS])
    if not data:
        raise ValueError('cannot export an empty ranking')
    runtime = Path.home() / '.cache/codex-runtimes/codex-primary-runtime/dependencies/node'
    node = Path(os.environ.get('ARTIFACT_NODE', str(runtime/'bin/node')))
    modules = Path(os.environ.get('ARTIFACT_NODE_MODULES', str(runtime/'node_modules')))
    if not node.is_file() or not (modules/'@oai/artifact-tool').is_dir():
        raise RuntimeError('artifact-tool runtime unavailable; set ARTIFACT_NODE and ARTIFACT_NODE_MODULES')
    destination.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix='.ranking_') as temporary:
        stage = Path(temporary)
        (stage/'node_modules').symlink_to(modules, target_is_directory=True)
        shutil.copyfile(Path(__file__).with_name('match_workbook_builder.mjs'), stage/'builder.mjs')
        with (stage/'data.json').open('w', encoding='utf-8') as stream:
            json.dump({'headers': HEADERS, 'rows': data}, stream, allow_nan=False)
        result = subprocess.run([str(node), str(stage/'builder.mjs'), str(stage/'data.json'), str(stage/'ranked.xlsx')],
                                capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError('spreadsheet generation failed: ' + result.stderr[-2000:])
        # Hard-link only when destination does not exist; no previous output overwritten.
        os.link(stage/'ranked.xlsx', destination)
        os.chmod(destination, 0o600)
    return destination
