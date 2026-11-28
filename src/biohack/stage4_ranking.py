"""Rank baseline hypotheses by bounded geometric and calibration evidence.

A score is a heuristic ranking, never a probability. A missing feature is
represented as None and contributes zero to the fixed-weight sum; it is also
listed in missing_evidence so missing data cannot be mistaken for disagreement.
Tick matches must be real OCR-label-to-tick associations, not synthetic labels.
"""
from __future__ import annotations

import numpy as np

DEFAULT_WEIGHTS = {'E': .35, 'T': .25, 'C': .15, 'G': .15, 'P': .10}


def rank_baselines(hypotheses: list[dict], segments: list[dict], image_shape: tuple[int, int], *,
                   tick_matches: list[dict] | None = None, panel_bounds: tuple[float, float, float, float] | None = None,
                   weights: dict[str, float] | None = None) -> list[dict]:
    """Rank hypotheses; every segment index and tick coordinate is original-frame.

    tick_matches contains dictionaries x, y and mz. panel_bounds, if known,
    is (left, top, right, bottom). Feature weights must sum to 1. The same
    sample ticks can support different hypotheses only when near each baseline;
    callers must not merge these hypotheses into a single spectrum.
    """
    wgt = dict(DEFAULT_WEIGHTS if weights is None else weights)
    if set(wgt) != set(DEFAULT_WEIGHTS) or any(not np.isfinite(v) or v < 0 for v in wgt.values()) or not np.isclose(sum(wgt.values()), 1):
        raise ValueError('weights must contain E,T,C,G,P, be nonnegative and sum to 1')
    height, width = image_shape
    if height <= 0 or width <= 0:
        raise ValueError('image shape must be positive')
    if panel_bounds is not None:
        left, top, right, bottom = panel_bounds
        if not (0 <= left < right <= width and 0 <= top < bottom <= height):
            raise ValueError('invalid panel bounds')
    output = []
    for hyp in hypotheses:
        slope, intercept = float(hyp['slope']), float(hyp['intercept'])
        indices = hyp['segment_indices']
        if not np.isfinite(slope) or not np.isfinite(intercept) or not indices or any(not isinstance(i, (int, np.integer)) or i < 0 or i >= len(segments) for i in indices):
            raise ValueError('invalid baseline or segment indices')
        selected = [segments[i] for i in indices]
        x = np.array([s['bottom_x'] for s in selected], float)
        y = np.array([s['bottom_y'] for s in selected], float)
        residual = np.abs(y - (slope*x + intercept))
        support = min(1., len(selected)/5.)
        span = min(1., float(np.ptp(x)) / max(1., width*.5))
        precision = float(np.exp(-np.median(residual)/3.))
        endpoint = float(np.clip(.35*support+.35*span+.30*precision, 0, 1))
        # Orientations near vertical and continuous runs are more consistent.
        geometric = None
        if all(s.get('tilt') is not None and s.get('continuity') is not None for s in selected):
            tilts = np.array([s['tilt'] for s in selected], float)
            continuity = np.array([s['continuity'] for s in selected], float)
            if np.all(np.isfinite(tilts)) and np.all(np.isfinite(continuity)):
                orient = float(np.exp(-np.median(np.abs(tilts-np.median(tilts)))/.05))
                geometric = float(np.clip(.5*orient+.5*np.median(continuity), 0, 1))
        colours = [s.get('rgb') for s in selected]
        colours = np.array([v for v in colours if v is not None and len(v)==3], dtype=float)
        colour = None
        if len(colours) >= 2 and np.all(np.isfinite(colours)):
            spread = np.linalg.norm(colours - np.median(colours, axis=0), axis=1)
            colour = float(np.exp(-np.median(spread)/30.))
        tick_score = None
        if tick_matches is not None:
            near = []
            for tick in tick_matches:
                try:
                    tx, ty, mz = float(tick['x']), float(tick['y']), float(tick['mz'])
                    if np.isfinite(tx) and np.isfinite(ty) and np.isfinite(mz) and abs(ty-(slope*tx+intercept)) <= max(5., height*.02):
                        near.append((tx,mz))
                except (KeyError, TypeError, ValueError):
                    continue
            near.sort()
            if len(near) >= 2:
                tx = np.array([p[0] for p in near]); mz = np.array([p[1] for p in near]);
                if np.all(np.diff(tx) > 0) and np.all(np.diff(mz) > 0):
                    coef = np.polyfit(tx,mz,1)
                    err = np.max(np.abs(mz-np.polyval(coef,tx)))
                    linear = float(np.exp(-err/max(np.ptp(mz)*.03, .05)))
                    tick_score = float(np.clip(min(1., len(near)/3.)*linear,0,1))
                else:
                    tick_score = 0.
            else:
                tick_score = 0.
        position = None
        if panel_bounds is not None:
            left, top, right, bottom = panel_bounds
            mid=(left+right)/2
            relative=(slope*mid+intercept-top)/(bottom-top)
            position=float(np.clip(1-abs(relative-.88)/.5,0,1))
        features = {'E':endpoint,'T':tick_score,'C':colour,'G':geometric,'P':position}
        missing = [key for key, value in features.items() if value is None]
        score = sum(wgt[key]*(features[key] if features[key] is not None else 0.) for key in wgt)
        output.append({**hyp, 'score':float(score), 'features':features, 'missing_evidence':missing,
                       'score_interpretation':'heuristic, not a calibrated probability'})
    output.sort(key=lambda h: h['score'], reverse=True)
    gap = (output[0]['score']-output[1]['score']) if len(output)>1 else None
    for rank, hyp in enumerate(output, 1):
        hyp['rank']=rank; hyp['score_gap']=gap if rank==1 else None
    return output
