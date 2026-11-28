"""Prepare experimental peak tables for later matching; does not perform matching.

Reads a local three-column CSV and writes private MGF, clean CSV, and QC files.
No library is accessed, precursor metadata inferred, or intensities rescaled.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile


HEADERS = ['Spectrum ID', 'm/z', 'Relative intensity']
ID_PATTERN = re.compile(r'\d+[a-z]?\Z')


def read_and_validate(source: Path) -> tuple[dict[str, list[tuple[Decimal, Decimal]]], list[dict], int]:
    """Return complete spectra, rejection diagnostics, and duplicate count.

    An invalid or conflicting measurement rejects its entire identified
    spectrum: silently dropping just a peak would alter the spectrum shape.
    Identical duplicates are collapsed and counted.
    """
    grouped: dict[str, dict[Decimal, Decimal]] = {}
    invalid: dict[str, list[str]] = {}
    issues: list[dict] = []
    duplicate_count = 0
    with source.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != HEADERS:
            raise ValueError('input CSV must have exactly Spectrum ID, m/z, Relative intensity columns')
        for line, row in enumerate(reader, 2):
            identifier = row.get('Spectrum ID') or ''
            if not ID_PATTERN.fullmatch(identifier):
                issues.append({'row': line, 'spectrum_id': identifier, 'reason': 'invalid spectrum ID'})
                continue
            grouped.setdefault(identifier, {})
            try:
                mz = Decimal(row.get('m/z') or '')
                intensity = Decimal(row.get('Relative intensity') or '')
                if not mz.is_finite() or mz <= 0 or not intensity.is_finite() or not 0 <= intensity <= 100:
                    raise ValueError('m/z must be positive and intensity must be in 0–100')
            except (InvalidOperation, ValueError) as error:
                invalid.setdefault(identifier, []).append(f'row {line}: invalid numerical measurement ({error})')
                continue
            if mz in grouped[identifier]:
                if grouped[identifier][mz] != intensity:
                    invalid.setdefault(identifier, []).append(f'row {line}: conflicting intensities for same m/z')
                else:
                    duplicate_count += 1
                continue
            grouped[identifier][mz] = intensity
    output = {}
    for identifier, peaks in grouped.items():
        reasons = invalid.get(identifier, [])
        if not peaks:
            reasons.append('no valid peaks')
        elif max(peaks.values()) == 0:
            reasons.append('all intensities are zero')
        if reasons:
            issues.append({'spectrum_id': identifier, 'reason': '; '.join(reasons)})
        else:
            output[identifier] = sorted(peaks.items())
    return dict(sorted(output.items())), issues, duplicate_count


def prepare(source: Path, output: Path, *, quality: Path | None = None) -> dict:
    """Prepare outputs in a new private directory, retaining optional QC JSON."""
    source = Path(source).resolve()
    output = Path(output).resolve()
    private_roots = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs')]
    if not any(root in output.parents for root in private_roots):
        raise ValueError('output must be inside cache/ or outputs/')
    if output.exists():
        raise FileExistsError(f'output directory already exists: {output}')
    if not source.is_file():
        raise ValueError('source CSV not found')
    spectra, issues, duplicates = read_and_validate(source)
    quality_data = None
    if quality is not None:
        with Path(quality).open(encoding='utf-8') as stream:
            quality_data = json.load(stream)
        if not isinstance(quality_data, dict):
            raise ValueError('quality JSON must map spectrum IDs to diagnostic values')
    output.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix='.prepare_') as tmp:
        stage = Path(tmp)
        with (stage / 'spectra.csv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream); writer.writerow(HEADERS)
            for identifier, peaks in spectra.items():
                for mz, intensity in peaks:
                    writer.writerow([identifier, format(mz, 'f'), format(intensity, 'f')])
        with (stage / 'spectra.mgf').open('w', encoding='utf-8', newline='\n') as stream:
            for identifier, peaks in spectra.items():
                stream.write(f'BEGIN IONS\nTITLE={identifier}\n')
                for mz, intensity in peaks:
                    stream.write(f'{format(mz, "f")} {format(intensity, "f")}\n')
                stream.write('END IONS\n\n')
        with source.open('rb') as stream:
            source_sha256 = hashlib.file_digest(stream, 'sha256').hexdigest()
        summary = {'source': str(source), 'source_sha256': source_sha256,
                   'interpretation': 'experimental; no independent ground-truth validation implied',
                   'spectra': len(spectra), 'peak_rows': sum(len(p) for p in spectra.values()),
                   'identical_duplicates_removed': duplicates, 'rejections': issues,
                   'quality_source': str(Path(quality).resolve()) if quality else None,
                   'quality_by_spectrum': {key: (quality_data.get(key, {'status': 'not supplied'})
                                               if quality_data is not None else {'status': 'not supplied'})
                                           for key in spectra},
                   'warning': 'Intensity values are preserved as supplied; no m/z calibration or library matching performed.'}
        (stage / 'preparation_qc.json').write_text(json.dumps(summary, indent=2, allow_nan=False), encoding='utf-8')
        # Empty data is not silently presented as a completed dataset.
        if not spectra:
            raise ValueError('no complete valid spectra available for preparation')
        output.mkdir(mode=0o700)
        for name in ('spectra.csv', 'spectra.mgf', 'preparation_qc.json'):
            os.replace(stage / name, output / name)
            os.chmod(output / name, 0o600)
    return {'directory': str(output), 'spectra': len(spectra),
            'peak_rows': sum(len(p) for p in spectra.values()), 'rejections': len(issues)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, help='three-column local peak CSV')
    parser.add_argument('--output', type=Path, required=True, help='new folder inside cache/ or outputs/')
    parser.add_argument('--quality', type=Path, help='optional JSON mapping IDs to QC details')
    args = parser.parse_args()
    try:
        result = prepare(args.source, args.output, quality=args.quality)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        parser.exit(2, f'Preparation failed: {error}\n')
    print(f"Prepared {result['spectra']} experimental spectra and {result['peak_rows']} peaks")
    print(f"Rejection records: {result['rejections']}; private output: {result['directory']}")
    print('No library was searched and no molecular structures were assigned.')


if __name__ == '__main__':
    main()
