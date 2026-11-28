"""Locally draw reconstructed stick spectra and reference/experiment mirrors.

Outputs are SVG so vectors remain legible when zooming. They contain derived
challenge data and must remain in the ignored private cache/ or outputs/ tree.
"""
from __future__ import annotations

import html
import math
import os
from pathlib import Path
import re


def _validate(peaks: list[tuple[float, float]], name: str) -> None:
    if not peaks:
        raise ValueError(f'{name} must contain at least one peak')
    for mz, intensity in peaks:
        if not math.isfinite(mz) or mz <= 0 or not math.isfinite(intensity) or not 0 <= intensity <= 100:
            raise ValueError(f'{name} peaks require finite positive m/z and intensities in 0–100')


def _file(path: Path, content: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            stream.write(content)
    except BaseException:
        path.unlink(missing_ok=True)
        raise


def _plot(reference: list[tuple[float, float]], experimental: list[tuple[float, float]],
          identifier: str, mirror: bool) -> str:
    # m/z positions are never rescaled before plotting: both spectra share one
    # linear horizontal axis and 0–100 intensity scales.
    values = reference + experimental if mirror else experimental
    lo, hi = min(mz for mz, _ in values), max(mz for mz, _ in values)
    margin = max((hi - lo) * .035, .5)
    lo, hi = max(0., lo - margin), hi + margin
    left, right, top, bottom = 95., 1120., 95., 610.
    center = (top + bottom) / 2 if mirror else bottom
    amplitude = (bottom - top) / 2 - 22 if mirror else bottom - top - 20
    def xp(mz: float) -> float:
        return left + (mz - lo) / (hi - lo) * (right - left)
    def label(x: float, y: float, text: str, attrs: str = '') -> str:
        return f'<text x="{x:.2f}" y="{y:.2f}" {attrs}>{html.escape(text)}</text>'
    output = ['<?xml version="1.0" encoding="UTF-8"?>',
              '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="700" viewBox="0 0 1200 700">',
              '<rect width="1200" height="700" fill="white"/>',
              '<g font-family="Arial, sans-serif" fill="#182d43">',
              label(left, 32, f'Spectrum {identifier}: '+('reference / experimental mirror' if mirror else 'reconstructed experimental spectrum'), 'font-size="22" font-weight="bold"'),
              label(left, 58, 'Experimental extraction; not an independent validation.', 'font-size="14" fill="#536579"'),
              f'<path d="M{left:.2f} {top:.2f} V{bottom:.2f} M{left:.2f} {center:.2f} H{right:.2f}" fill="none" stroke="#38536b" stroke-width="1.4"/>']
    for tick in range(6):
        x=left + tick / 5 * (right-left); mz=lo + tick / 5 * (hi-lo)
        output.extend([f'<line x1="{x:.2f}" y1="{center-4:.2f}" x2="{x:.2f}" y2="{center+4:.2f}" stroke="#38536b"/>',
                       label(x, bottom+25, f'{mz:.2f}', 'font-size="12" text-anchor="middle"')])
    def sticks(peaks, direction, color):
        for mz, intensity in peaks:
            x=xp(mz); y=center + direction * intensity / 100 * amplitude
            output.append(f'<line x1="{x:.2f}" y1="{center:.2f}" x2="{x:.2f}" y2="{y:.2f}" stroke="{color}" stroke-width="1.6"><title>{mz:.5f} m/z; {intensity:.2f}%</title></line>')
    if mirror:
        sticks(reference, -1, '#ba5439')
        sticks(experimental, 1, '#286998')
        output.extend([label(right, top-22, 'Reference (above)', 'font-size="13" text-anchor="end" fill="#ba5439"'),
                       label(right, bottom+50, 'Experimental (below)', 'font-size="13" text-anchor="end" fill="#286998"'),
                       label(left-12, top+17, '100', 'font-size="12" text-anchor="end"'),
                       label(left-12, center+4, '0', 'font-size="12" text-anchor="end"'),
                       label(left-12, bottom-10, '100', 'font-size="12" text-anchor="end"')])
    else:
        sticks(experimental, -1, '#286998')
        for tick in range(0,101,25):
            y=center-tick/100*amplitude
            output.extend([f'<line x1="{left-5:.2f}" y1="{y:.2f}" x2="{left:.2f}" y2="{y:.2f}" stroke="#38536b"/>',
                           label(left-10,y+4,str(tick),'font-size="12" text-anchor="end"')])
    output.extend([label((left+right)/2, 680, 'm/z', 'font-size="15" text-anchor="middle"'),
                   '<text x="20" y="350" transform="rotate(-90 20 350)" font-size="14" text-anchor="middle">Relative intensity (%)</text>',
                   '</g></svg>'])
    return '\n'.join(output)


def render_spectrum_plots(reference: list[tuple[float, float]], experimental: list[tuple[float, float]],
                          output_dir: Path, spectrum_id: str) -> dict[str, Path]:
    """Save experimental reconstruction and mirror plots without overwriting.

    Reference and experiment are (m/z, relative intensity) pairs. Mirror plot
    shares the true m/z axis; reference sticks are above, experiment below.
    """
    _validate(reference, 'reference')
    _validate(experimental, 'experimental spectrum')
    if not re.fullmatch(r'[0-9]+[a-z]?', spectrum_id):
        raise ValueError('spectrum ID must be digits with an optional lowercase panel suffix')
    output_dir = Path(output_dir).resolve()
    private_roots = [(Path.cwd() / name).resolve() for name in ('cache', 'outputs')]
    if not any(root in output_dir.parents for root in private_roots):
        raise ValueError('output directory must be inside private cache/ or outputs/')
    output_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    reconstruction=output_dir / f'{spectrum_id}_reconstructed.svg'
    mirror=output_dir / f'{spectrum_id}_mirror.svg'
    if reconstruction.exists() or mirror.exists():
        raise FileExistsError('plot already exists; choose a new output directory')
    _file(reconstruction, _plot(reference,experimental,spectrum_id,False))
    try:
        _file(mirror,_plot(reference,experimental,spectrum_id,True))
    except BaseException:
        reconstruction.unlink(missing_ok=True)
        raise
    return {'reconstruction':reconstruction, 'mirror':mirror}
