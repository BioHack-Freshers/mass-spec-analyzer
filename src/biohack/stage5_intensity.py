"""Experimental height-normalised intensity from cached Stage 4 geometry.

No Y axis is required. Linearity and a zero baseline are recorded assumptions
when labels are unavailable, not claims of independent validation.
"""
from __future__ import annotations
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

from biohack.batch_recovery import cached_mask, sha256
from biohack.binarize import binarize_rgb
from biohack.reverse_geometry import detect_endpoint_baselines

MISSING_AXIS_REASONS = {
    'ValueError: no visible left y-axis for checking a linear intensity scale',
    'ValueError: insufficient numeric y-axis labels to check linear intensity',
}


def check_scale_evidence(image: Image.Image, x_axis: float, *, timeout: int = 8) -> dict:
    """OCR left margin for explicit incompatible scale labels, entirely locally.

    No detected text is NOT proof of a linear scale or absence of clipping.
    Numeric intensity information is left to the earlier Stage 4 y-axis check.
    """
    executable = shutil.which('tesseract')
    if not executable:
        raise ValueError('local Tesseract unavailable for scale evidence screening')
    right = min(image.width, max(80, int(x_axis + image.width * .05)))
    with tempfile.TemporaryDirectory(dir='cache') as folder:
        path = Path(folder) / 'scale.png'
        image.crop((0, 0, right, image.height)).convert('L').save(path)
        result = subprocess.run([executable, str(path), 'stdout', '--psm', '11'],
                                capture_output=True, text=True, check=True, timeout=timeout)
    # Never persist OCR text, which can include challenge metadata.
    text = result.stdout.lower()
    if re.search(r'(?<![a-z])(log(?:arithmic|arithm|10|2)?|ln)(?![a-z])', text):
        raise ValueError('possible logarithmic intensity label requires review')
    return {'screen': 'local OCR left margin for log label',
            'result': 'no log label detected; not proof of linearity'}


def normalize_segments(segments: list[dict], baseline: dict, calibration: dict) -> list[dict]:
    """Apply cached source-frame baseline and m/z calibration to matched lines."""
    if len(segments) < 3:
        raise ValueError('fewer than three suitable spectral candidates')
    if any(s['top_y'] <= 2 or s.get('possible_border_or_axis') for s in segments):
        raise ValueError('possible clipped peak, border or axis')
    slope = float(baseline['slope']); intercept = float(baseline['intercept'])
    m = float(calibration['slope_mz_per_pixel']); b = float(calibration['intercept_mz'])
    if not all(math.isfinite(v) for v in (slope, intercept, m, b)) or m <= 0:
        raise ValueError('invalid baseline or mass calibration')
    angle=math.atan(slope); c,s=math.cos(angle),math.sin(angle)
    heights=[(slope*seg['top_x']+intercept-seg['top_y'])/math.sqrt(1+slope*slope)
             for seg in segments]
    if any(not math.isfinite(h) or h<=0 for h in heights):
        raise ValueError('invalid peak height')
    maximum=max(heights)
    peaks=[]; seen=set()
    for seg,h in zip(segments,heights):
        x=c*seg['bottom_x']+s*seg['bottom_y']
        if not float(calibration['x_min']) <= x <= float(calibration['x_max']):
            continue
        mz=m*x+b
        if not math.isfinite(mz) or mz<=0 or mz in seen:
            raise ValueError('invalid or duplicate candidate m/z')
        seen.add(mz)
        peaks.append({'mz':mz, 'relative_intensity':100*h/maximum,
                      'confidence':'B', 'height_pixels':h,
                      'top_x':seg['top_x'], 'top_y':seg['top_y'],
                      'bottom_x':seg['bottom_x'], 'bottom_y':seg['bottom_y'],
                      'width_pixels':seg['width']})
    if not peaks:
        raise ValueError('no peak lies within labelled m/z range')
    return peaks


def process_cached(image: Path, previous: dict, threshold: float=20.) -> dict:
    """Recover a previous missing-Y case, using its cached baseline and scale."""
    if previous.get('reason') not in MISSING_AXIS_REASONS:
        raise ValueError('previous failure is not an eligible missing-Y case')
    digest=sha256(image)
    if digest != previous.get('source_sha256') or previous.get('threshold') != threshold:
        raise ValueError('cached geometry does not match source image and threshold')
    hypotheses=previous.get('hypotheses') or []
    calibration=previous.get('calibration') or {}
    if not hypotheses or not calibration or previous.get('failure_stage') != 'y-axis scale':
        raise ValueError('cached baseline or mass calibration is unavailable')
    best=hypotheses[0]
    if len(hypotheses)>1 and (best.get('score_gap') is None or best['score_gap']<.10):
        raise ValueError('competing baseline hypotheses have similar scores')
    with Image.open(image) as src: rgb=src.convert('RGB')
    array=np.asarray(rgb); mask=cached_mask(image,digest,threshold)
    if mask is None or mask.shape != array.shape[:2]: mask=binarize_rgb(array,threshold)
    segments, reconstructed=detect_endpoint_baselines(mask,array)
    if len(segments) != previous.get('segment_count'):
        raise ValueError('recomputed segment geometry differs from cached results')
    # The old record stored segment indices rather than the segment vectors.
    # Reconstruct on the same source and require an exact matching hypothesis.
    wanted=set(best['segment_indices'])
    matches=[h for h in reconstructed if set(h['segment_indices'])==wanted
             and abs(h['slope']-best['slope'])<1e-7
             and abs(h['intercept']-best['intercept'])<1e-5]
    if len(matches)!=1:
        raise ValueError('cached baseline cannot be uniquely matched to recomputed segments')
    selected=[segments[i] for i in best['segment_indices'] if not segments[i].get('possible_border_or_axis')]
    for segment in selected:
        x=int(round(segment['bottom_x']));y=int(round(best['slope']*x+best['intercept']))
        if 0<=x<mask.shape[1] and y+8<mask.shape[0] and np.count_nonzero(mask[y+3:y+9,x])>=5:
            raise ValueError('candidate passes through baseline; possible gridline')
    peaks=normalize_segments(selected,best,calibration)
    evidence=check_scale_evidence(rgb,min(s['bottom_x'] for s in selected))
    return {'version':1,'image':image.name,'spectrum_id':image.stem,'status':'B',
            'reason':'experimental; peak identity and panel boundaries need review',
            'source_sha256':digest,'threshold':threshold,'weights':previous.get('weights'),
            'score':previous.get('score'),'score_margin':previous.get('score_margin'),
            'hypotheses':hypotheses,'calibration':calibration,'peaks':peaks,
            'measurement_confidence':'preliminary',
            'intensity_method':'corrected peak-height normalisation',
            'linearity':'assumed (not independently confirmed)',
            'baseline_assumption':'zero-intensity baseline assumed',
            'scale_evidence':evidence,
            'panel_boundary_confidence':'unverified; single panel assumed',
            'baseline_confidence':'heuristic score; not probability',
            'mass_calibration_confidence':calibration.get('confidence','unknown'),
            'warnings':['Only detected strong segments are used; weak peaks may be missed',
                        'No detected log label does not establish linearity',
                        'Peak identity and untruncated maximum are not independently validated']}
