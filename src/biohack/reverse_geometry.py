"""Experimental endpoint-voting geometry for stick spectra.

Returned objects are hypotheses, not verified peaks or calibrated measurements.
Coordinates are original image pixels with y increasing downward. The method
cannot establish printed panel identifiers, axis scales, or distinguish every
border/gridline from a spectrum stick.
"""
from __future__ import annotations

import numpy as np


def detect_vertical_segments(mask: np.ndarray, rgb: np.ndarray | None = None, *,
                             min_length: int | None = None, max_gap: int = 2,
                             max_tilt: float = .12, tilt_step: float = .02,
                             min_continuity: float = .80) -> list[dict]:
    """Find narrow, near-vertical runs using a discretised x(y) line transform.

    Long segments seed baseline estimation. Coordinates and measured colours
    remain in the original image frame. Adjacent runs are merged conservatively.
    """
    mask = np.asarray(mask)
    if mask.ndim != 2 or not mask.size or not np.all((mask == 0) | (mask == 1)):
        raise ValueError('mask must be a nonempty 2D binary array')
    h,w=mask.shape
    if rgb is not None and (rgb.shape != (h,w,3) or rgb.dtype != np.uint8):
        raise ValueError('RGB dimensions must match mask')
    if min_length is None: min_length=max(12, min(100, round(h*.15)))
    if min_length < 3 or max_gap < 0 or tilt_step <= 0 or max_tilt < 0:
        raise ValueError('invalid segment detection parameters')
    y,x=np.nonzero(mask)
    if not len(y): return []
    results=[]
    for tilt in np.arange(-max_tilt, max_tilt+tilt_step/2, tilt_step):
        # Center line coordinate at image midpoint for stable grouping.
        bins=np.rint(x-tilt*(y-h/2)).astype(np.int32)
        order=np.lexsort((y,bins)); bx=bins[order]; yy=y[order]
        cuts=np.flatnonzero((np.diff(bx)!=0) | (np.diff(yy)>max_gap+1))+1
        edges=np.r_[0,cuts,len(order)]
        for a,b in zip(edges[:-1],edges[1:]):
            if b-a < min_length*.7: continue
            inds=order[a:b]; ys=y[inds]; length=int(ys[-1]-ys[0]+1)
            if length<min_length: continue
            continuity=float(len(np.unique(ys))/length)
            if continuity < min_continuity: continue
            ytop,ybottom=int(ys[0]),int(ys[-1])
            xb=float(np.median(x[inds][ys>=ybottom-2]))
            xt=float(np.median(x[inds][ys<=ytop+2]))
            if xb < w*.015 or xb > w*.985: continue
            colour=None; variance=None
            if rgb is not None:
                sample=rgb[y[inds],x[inds]].astype(float)
                colour=np.median(sample,axis=0).tolist()
                variance=float(np.median(np.linalg.norm(sample-np.median(sample,axis=0),axis=1)))
            results.append({'top_x':xt,'top_y':float(ytop),'bottom_x':xb,'bottom_y':float(ybottom),
                            'length':float(length),'width':1,'tilt':float(tilt),
                            'continuity':continuity,'rgb':colour,'colour_deviation':variance})
    # Merge multiple transform bins and alternative angles representing one line.
    results.sort(key=lambda d:(-d['length']*d['continuity'],d['bottom_x']))
    selected=[]
    for item in results:
        for other in selected:
            overlap = min(item['bottom_y'], other['bottom_y']) - max(item['top_y'], other['top_y']) + 1
            if abs(item['bottom_x']-other['bottom_x']) <= 3 and overlap >= .6 * item['length']:
                break
        else: selected.append(item)
    # Join overlapping fragments on the same line: angle discretisation can
    # split a long stick and otherwise create false endpoint clusters. Never
    # bridge separate panels or disjoint segments with a substantial gap.
    selected.sort(key=lambda d:(d['bottom_x'], d['top_y']))
    joined=[]
    for item in selected:
        match=None
        for prior in joined:
            overlap=min(item['bottom_y'],prior['bottom_y'])-max(item['top_y'],prior['top_y'])
            if abs(item['bottom_x']-prior['bottom_x']) <= 2 and overlap >= -max_gap:
                match=prior; break
        if match is None:
            joined.append(dict(item)); continue
        if item['top_y'] < match['top_y']:
            match['top_x'],match['top_y']=item['top_x'],item['top_y']
        if item['bottom_y'] > match['bottom_y']:
            match['bottom_x'],match['bottom_y']=item['bottom_x'],item['bottom_y']
        match['length']=match['bottom_y']-match['top_y']+1
        match['continuity']=min(match['continuity'],item['continuity'])
    # A vertical segment at the edge of a long horizontal rule is ambiguous:
    # it may be a border/axis. Flag it instead of treating it as a verified peak.
    for item in joined:
        row=int(item['bottom_y']); bx=round(item['bottom_x'])
        xs=np.flatnonzero(mask[row])
        gaps=np.flatnonzero(np.diff(xs)>2)+1
        runs=np.split(xs,gaps)
        item['possible_border_or_axis']=any(len(run)>1 and run[-1]-run[0]>=w*.25 and
            (abs(bx-int(run[0]))<=3 or abs(bx-int(run[-1]))<=3) for run in runs)
    return sorted(joined,key=lambda d:(d['bottom_y'],d['bottom_x']))


def find_baselines(segments: list[dict], image_width: int, *, min_support: int = 3,
                   endpoint_tolerance: float = 3.0, max_slope: float = .15,
                   min_span_fraction: float = .12) -> list[dict]:
    """Robust endpoint voting for one or more baseline hypotheses.

    Returns least-squares slopes/intercepts and supporting segment indices. A
    hypothesis requires multiple distributed endpoints. This is geometric
    evidence only, and can group a y-axis with peaks if it terminates there.
    """
    if image_width < 1 or min_support < 2 or endpoint_tolerance <= 0: raise ValueError('invalid baseline parameters')
    if len(segments)<min_support:return []
    x=np.array([d['bottom_x'] for d in segments],float); y=np.array([d['bottom_y'] for d in segments],float)
    # Flagged graph boundaries are not allowed to inflate baseline support.
    remaining={i for i, segment in enumerate(segments) if not segment.get('possible_border_or_axis', False)}; output=[]
    while len(remaining)>=min_support:
        idx=sorted(remaining); hypotheses=[]
        # Endpoints have measurement uncertainty. Include a horizontal model
        # for every segment as well as slopes from separated endpoint pairs.
        for i in idx:
            hypotheses.append((0., y[i]))
        for pos,i in enumerate(idx):
            for j in idx[pos+1:]:
                dx=x[j]-x[i]
                if abs(dx)<image_width*.06:continue
                slope=(y[j]-y[i])/dx
                if abs(slope)<=max_slope:hypotheses.append((float(slope),float(y[i]-slope*x[i])))
        best=None
        for slope,intercept in hypotheses:
            members=[i for i in idx if abs(y[i]-(slope*x[i]+intercept))<=endpoint_tolerance]
            if len(members)<min_support:continue
            span=float(np.ptp(x[members]))
            if span<image_width*min_span_fraction:continue
            rms=float(np.sqrt(np.mean((y[members]-(slope*x[members]+intercept))**2)))
            score=(len(members),span,-rms)
            if best is None or score>best[0]:best=(score,members)
        if best is None:break
        members=best[1]
        slope,intercept=np.polyfit(x[members],y[members],1)
        rms=float(np.sqrt(np.mean((y[members]-(slope*x[members]+intercept))**2)))
        output.append({'slope':float(slope),'intercept':float(intercept),
                       'support':len(members),'span_pixels':float(np.ptp(x[members])),
                       'rms_pixels':rms,'segment_indices':members,
                       'status':'candidate_requires_review'})
        remaining.difference_update(members)
    return sorted(output, key=lambda d: (-d['support'], d['rms_pixels'], d['intercept']))


def detect_endpoint_baselines(mask: np.ndarray, rgb: np.ndarray | None = None, **kwargs) -> tuple[list[dict],list[dict]]:
    segments=detect_vertical_segments(mask,rgb,**kwargs)
    return segments,find_baselines(segments,mask.shape[1])
