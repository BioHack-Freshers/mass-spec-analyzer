"""Export accepted peak candidates as private CSV and XLSX, plus separate QC.

Only records explicitly marked verified=True are written. 'verified' here means
accepted by the algorithm, not manually confirmed. Callers must supply review
status and other uncertainty in qc_records; this exporter does not validate
spectral measurements or infer missing intensities.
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
from typing import Iterable


def export_results(records: Iterable[dict], qc_records: Iterable[dict], output_dir: Path) -> dict[str, Path]:
    """Write results to a new directory beneath local cache/ or outputs/.

    Each accepted record contains spectrum_id (string), mz (number),
    relative_intensity (number from 0 to 100), and verified=True. Missing,
    unaccepted, or invalid measurements never become numerical data.
    Exact duplicate masses within a spectrum are omitted only when intensities
    match; conflicting duplicates cause an error rather than a silent choice.
    """
    output_dir = Path(output_dir).resolve()
    allowed = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs')]
    if not any(root in output_dir.parents for root in allowed):
        raise ValueError('output directory must be inside local cache/ or outputs/')
    if output_dir.exists():
        raise FileExistsError(f'output directory already exists: {output_dir}')
    accepted = {}
    for record in records:
        if record.get('verified') is not True:
            continue
        identifier = record.get('spectrum_id')
        if not isinstance(identifier, str) or not re.fullmatch(r'[0-9]+[a-z]?', identifier):
            raise ValueError('spectrum_id must be a numeric string with optional lowercase panel suffix')
        mz, intensity = record.get('mz'), record.get('relative_intensity')
        if isinstance(mz, bool) or isinstance(intensity, bool) or not isinstance(mz, (int, float)) or not isinstance(intensity, (int, float)):
            raise ValueError('accepted measurements must have numeric m/z and intensity')
        if not math.isfinite(mz) or mz <= 0 or not math.isfinite(intensity) or not 0 <= intensity <= 100:
            raise ValueError('accepted measurements must have positive finite m/z and intensity within 0–100')
        key = (identifier, mz)
        if key in accepted and accepted[key] != intensity:
            raise ValueError(f'conflicting measurements for spectrum {identifier} at m/z {mz}')
        accepted[key] = intensity
    peaks = [[key[0], key[1], accepted[key]] for key in sorted(accepted)]
    qc = list(qc_records)
    headers = sorted({str(k) for item in qc for k in item}) or ['status']
    def qc_value(value):
        if value is None or isinstance(value, (str, bool, int)):
            return value
        if isinstance(value, float) and math.isfinite(value):
            return value
        return json.dumps(value, ensure_ascii=False, default=str)
    qc_rows = [[qc_value(item.get(key)) for key in headers] for item in qc]
    runtime_root = Path.home() / '.cache/codex-runtimes/codex-primary-runtime/dependencies/node'
    node = Path(os.environ.get('ARTIFACT_NODE', str(runtime_root / 'bin/node')))
    modules = Path(os.environ.get('ARTIFACT_NODE_MODULES', str(runtime_root / 'node_modules')))
    if not node.is_file() or not (modules / '@oai/artifact-tool').is_dir():
        raise RuntimeError('artifact-tool runtime unavailable; set ARTIFACT_NODE and ARTIFACT_NODE_MODULES')
    output_dir.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.TemporaryDirectory(dir=output_dir.parent, prefix='.spreadsheet_') as temp:
        staging = Path(temp)
        (staging / 'node_modules').symlink_to(modules, target_is_directory=True)
        shutil.copyfile(Path(__file__).with_name('workbook_builder.mjs'), staging / 'workbook_builder.mjs')
        with (staging / 'input.json').open('w', encoding='utf-8') as stream:
            json.dump({'peaks': peaks, 'qc_headers': headers, 'qc_rows': qc_rows}, stream, ensure_ascii=False, allow_nan=False)
        subprocess.run([str(node), str(staging / 'workbook_builder.mjs'), str(staging / 'input.json'), str(staging)], check=True, capture_output=True, text=True)
        with (staging / 'spectrum_peaks.csv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream)
            writer.writerow(['Spectrum ID', 'm/z', 'Relative intensity'])
            writer.writerows(peaks)
        # Move the three requested deliverables only; scratch JSON/visuals are removed.
        output_dir.mkdir(mode=0o700)
        for name in ('spectrum_peaks.csv', 'spectrum_peaks.xlsx', 'quality_control.xlsx'):
            os.replace(staging / name, output_dir / name)
            os.chmod(output_dir / name, 0o600)
    return {'csv': output_dir / 'spectrum_peaks.csv', 'xlsx': output_dir / 'spectrum_peaks.xlsx',
            'qc_xlsx': output_dir / 'quality_control.xlsx'}
