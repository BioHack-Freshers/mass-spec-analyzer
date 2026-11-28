"""Resume local Stage 4 recovery; keep ambiguous hypotheses and per-image outcomes.

Experimental: only single-panel stick spectra with tick-anchored x-axis OCR
and independently evidenced linear y-scale receive preliminary intensities.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

import numpy as np
from PIL import Image

from biohack.binarize import binarize_rgb
from biohack.batch_recovery import cached_mask, sha256
from biohack.ocr_recovery import parse_words, recover_calibration
from biohack.reverse_geometry import detect_endpoint_baselines
from biohack.stage4_ranking import rank_baselines

VERSION = 1


def remaining_images() -> list[str]:
    original = Path('cache/stage3_original_v2')
    recovery = Path('cache/recovery_batch/images')
    names = set()
    for folder in (original, recovery):
        if not folder.is_dir():
            raise ValueError(f'missing previous results: {folder}')
        for path in folder.glob('*.json'):
            obj = json.loads(path.read_text())
            if folder == recovery or obj.get('status') == 'unresolved':
                name = obj.get('image')
                if not isinstance(name, str) or Path(name).name != name:
                    raise ValueError(f'invalid image name in {path}')
                names.add(name)
    return sorted(names)


def _y_scale(image: Image.Image, mask: np.ndarray, segments: list[dict], baseline: dict,
             peak_segments: list[dict]) -> dict:
    """Find a linear y scale from at least three aligned numeric labels.

    A probable vertical axis left of all the peaks and local OCR are required.
    No colour, orientation or numeric result is inferred from absent labels.
    """
    first_x = min(p['bottom_x'] for p in peak_segments)
    base_y = baseline['slope'] * first_x + baseline['intercept']
    left_axis = [s for s in segments if s.get('possible_border_or_axis')
                 and s['bottom_x'] < first_x - 5
                 and abs(s['bottom_y'] - (baseline['slope']*s['bottom_x'] + baseline['intercept'])) <= 6
                 and s['length'] >= image.height*.15]
    if not left_axis:
        raise ValueError('no visible left y-axis for checking a linear intensity scale')
    axis = max(left_axis, key=lambda s: s['bottom_x'])
    x_axis = int(axis['bottom_x'])
    left = max(0, x_axis - max(100, round(image.width*.18)))
    top = max(0, int(axis['top_y']) - 5)
    bottom = min(image.height, int(base_y)+8)
    if x_axis - left < 10 or bottom - top < 10:
        raise ValueError('y-axis labels crop is too small')
    with tempfile.TemporaryDirectory(dir='cache') as folder:
        p = Path(folder)/'yaxis.png'
        image.crop((left,top,x_axis,bottom)).convert('L').save(p)
        run = subprocess.run(['tesseract',str(p),'stdout','--psm','6','-c',
                              'tessedit_char_whitelist=0123456789.', 'tsv'],
                             text=True,capture_output=True,check=True,timeout=20)
    labels = parse_words(run.stdout,(left,top),1)
    labels = sorted(labels,key=lambda x:x['label_y'])
    # Distinct labels near the axis; reject text blocks, ambiguous signs and non-monotonic values.
    labels = [p for p in labels if p['confidence'] >= 65 and 0 <= x_axis-p['label_x'] <= (x_axis-left)]
    if len(labels) < 3:
        raise ValueError('insufficient numeric y-axis labels to check linear intensity')
    ys=np.array([p['label_y'] for p in labels]); vals=np.array([p['mz'] for p in labels])
    if not np.all(np.diff(ys)>3) or not np.all(np.diff(vals)<0):
        raise ValueError('numeric y-axis labels are not a consistent decreasing scale')
    a,b=np.polyfit(ys,vals,1)
    if a>=0 or np.max(abs(vals-(a*ys+b))) > max(.05, np.ptp(vals)*.025):
        raise ValueError('numeric y-axis labels do not establish a linear scale')
    # Numeric labels must correspond to marks at the candidate y-axis: look for
    # short horizontal foreground runs in the immediate axis vicinity.
    matches=0
    for row in labels:
        y=int(round(row['label_y'])); ya=max(0,y-5); yb=min(mask.shape[0],y+6)
        xa=max(0,x_axis-12); xb=min(mask.shape[1],x_axis+3)
        if ya<yb and np.max(mask[ya:yb,xa:xb].sum(axis=1))>=4: matches+=1
    if matches<3: raise ValueError('numeric y-axis labels do not match visible tick marks')
    return {'slope':float(a),'intercept':float(b),'labels':labels,'matched_ticks':matches,
            'assumption':'linear y scale inferred from OCR labels; review required'}


def process_image(image: Path, threshold: float = 20, max_pixels: int = 25_000_000,
                  max_foreground: int = 350_000, weights: dict | None = None) -> dict:
    started=time.perf_counter(); stage='load'
    result={'version':VERSION,'image':image.name,'spectrum_id':image.stem,'status':'C',
            'reason':'not processed','score':None,'score_margin':None,'hypotheses':[],
            'peaks':[], 'measurement_confidence':'unresolved'}
    try:
        digest=sha256(image); result['source_sha256']=digest
        with Image.open(image) as src:
            if src.width * src.height > max_pixels: raise ValueError(f'image exceeds {max_pixels} pixel safety limit')
            rgb=src.convert('RGB')
        rgb_array=np.asarray(rgb)
        stage='binary';mask=cached_mask(image,digest,threshold)
        if mask is None or mask.shape != rgb_array.shape[:2]:
            mask=binarize_rgb(rgb_array,threshold); result['mask_source']='recomputed'
        else: result['mask_source']='verified_cache'
        if np.count_nonzero(mask)>max_foreground: raise ValueError(f'foreground exceeds {max_foreground} pixel safety limit')
        stage='baseline hypotheses'; segments, hypotheses=detect_endpoint_baselines(mask,rgb_array)
        result['segment_count']=len(segments)
        if not hypotheses: raise ValueError('no distributed endpoint-baseline hypotheses')
        if len(hypotheses)>8: raise ValueError('more than 8 baseline hypotheses; panel layout ambiguous')
        # Compute evidence features for all hypotheses before attempting OCR.
        ranked=rank_baselines(hypotheses,segments,mask.shape,weights=weights)
        result['hypotheses']=ranked
        stage='x-axis calibration'; fits=[]; failures=[]
        for hyp in ranked:
            indices=hyp['segment_indices']; ss=[segments[i] for i in indices]
            xs=[s['bottom_x'] for s in ss]; left=max(0,int(min(xs)-rgb.width*.08));right=min(rgb.width-1,int(max(xs)+rgb.width*.08))
            slope=float(hyp['slope']); intercept=float(hyp['intercept']); yy=slope*left+intercept
            end=slope*right+intercept
            box=(0,max(0,int(min(yy,end)-rgb.height*.025)),rgb.width,min(rgb.height,int(max(yy,end)+max(35,rgb.height*.16))))
            angle=math.atan(slope); c,s=math.cos(angle),math.sin(angle)
            matrix=np.array([[c,s,0],[-s,c,0],[0,0,1.]])
            try:
                fit=recover_calibration(rgb,mask,box,yy,left,right,matrix,baseline_slope=slope)
                fit['hypothesis_index']=ranked.index(hyp);fits.append(fit)
            except (ValueError,OSError,subprocess.SubprocessError) as error:
                failures.append({'hypothesis_index':ranked.index(hyp),'reason':str(error)})
        result['calibration_failures']=failures
        if not fits: raise ValueError('no hypothesis has a reliable tick-anchored x-axis calibration')
        # Multiple calibrated baselines cannot be merged; panel identifiers are
        # not recoverable here, so preserve the hypotheses and request review.
        if len(fits)!=1:
            raise ValueError('multiple calibrated baselines: panel identity is ambiguous')
        fit=fits[0]; hyp=ranked[fit['hypothesis_index']]
        tick_matches=[{'x':p['tick_x'],'y':p['tick_y'],'mz':p['mz']} for p in fit['labels']]
        ranked=rank_baselines(hypotheses,segments,mask.shape,tick_matches=tick_matches,weights=weights)
        result['hypotheses']=ranked;result['calibration']=fit
        # Only use the fitted hypothesis when it is uniquely best by a clear margin.
        best=ranked[0];result['score']=best['score'];result['score_margin']=best['score_gap']
        if set(best['segment_indices'])!=set(hyp['segment_indices']):
            raise ValueError('numeric labels and geometry disagree on the best baseline')
        if len(ranked)>1 and (best['score_gap'] is None or best['score_gap'] < .10):
            raise ValueError('competing baseline hypotheses have similar scores')
        ss=[segments[i] for i in best['segment_indices'] if not segments[i].get('possible_border_or_axis')]
        if len(ss)<3: raise ValueError('fewer than three suitable peak candidates')
        if any(s['top_y'] <= 2 for s in ss): raise ValueError('possible truncated peak at image boundary')
        # Grid lines crossing the baseline cannot safely normalise peaks.
        for segment in ss:
            x=int(round(segment['bottom_x'])); y=int(round(best['slope']*x+best['intercept']))
            if 0<=x<mask.shape[1] and y+8<mask.shape[0] and np.count_nonzero(mask[y+3:y+9,x]) >= 5:
                raise ValueError('candidate passes through baseline; possible gridline')
        stage='y-axis scale'; result['y_scale']=_y_scale(rgb,mask,segments,best,ss)
        stage='intensities'
        angle=math.atan(best['slope']);c,s=math.cos(angle),math.sin(angle)
        heights=[(best['slope']*seg['top_x']+best['intercept']-seg['top_y'])/math.sqrt(1+best['slope']**2) for seg in ss]
        if any(h<=0 for h in heights): raise ValueError('invalid peak height')
        maximum=max(heights)
        peaks=[]
        for seg,height in zip(ss,heights):
            x=c*seg['bottom_x']+s*seg['bottom_y']
            if not fit['x_min']<=x<=fit['x_max']: continue
            mz=fit['slope_mz_per_pixel']*x+fit['intercept_mz']
            if not np.isfinite(mz) or mz<=0: continue
            peaks.append({'mz':float(mz),'relative_intensity':float(100*height/maximum),
                          'confidence':'B','top_x':seg['top_x'],'top_y':seg['top_y'],
                          'bottom_x':seg['bottom_x'],'bottom_y':seg['bottom_y'],
                          'height_pixels':float(height),'width_pixels':seg['width']})
        if not peaks: raise ValueError('no peak lies within labelled m/z range')
        result['peaks']=peaks; result['status']='B';result['measurement_confidence']='preliminary'
        result['reason']='experimental; peak identity, panel and scale require review'
    except Exception as error:
        result['failure_stage']=stage;result['reason']=f'{type(error).__name__}: {error}'
    result['elapsed_seconds']=time.perf_counter()-started
    return result


def save_atomic(path:Path,obj:dict) -> None:
    path.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
    fd,tmp=tempfile.mkstemp(dir=path.parent,prefix='.stage4-',suffix='.json')
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as out:
            json.dump(obj,out,indent=2,allow_nan=False);out.flush();os.fsync(out.fileno())
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)


def main() -> None:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--image-folder',type=Path,default=Path('data/spectra_images'))
    p.add_argument('--output',type=Path,default=Path('cache/stage4_batch/images'))
    p.add_argument('--threshold',type=float,default=20.)
    p.add_argument('--timeout',type=float,default=30.)
    p.add_argument('--jobs',type=int,default=1,help='maximum concurrent worker processes (1 to 3)')
    p.add_argument('--weights',nargs=5,type=float,metavar=('E','T','C','G','P'),default=[.35,.25,.15,.15,.10])
    p.add_argument('--worker-image',type=Path,help=argparse.SUPPRESS)
    p.add_argument('--worker-output',type=Path,help=argparse.SUPPRESS)
    args=p.parse_args()
    weights=dict(zip(('E','T','C','G','P'),args.weights))
    if any(not math.isfinite(v) or v < 0 for v in weights.values()) or not math.isclose(sum(weights.values()),1.,abs_tol=1e-6):
        p.error('weights must be finite nonnegative values summing to one')
    if args.worker_image:
        save_atomic(args.worker_output,process_image(args.worker_image,args.threshold,weights=weights));return
    if not 1 <= args.jobs <= 3:
        p.error('jobs must be between 1 and 3')
    if not math.isfinite(args.threshold) or args.threshold<0 or not math.isfinite(args.timeout) or args.timeout<=0:
        p.error('threshold and timeout must be finite, nonnegative and positive respectively')
    try:names=remaining_images()
    except (OSError,ValueError,KeyError) as e:p.error(str(e))
    args.output.mkdir(parents=True,exist_ok=True,mode=0o700)
    totals={'A':0,'B':0,'C':0};start=time.perf_counter()
    def run_one(name):
        source=args.image_folder/name; output=args.output/(name+'.json'); result=None
        try:
            digest=sha256(source)
            if output.exists():
                existing=json.loads(output.read_text())
                if existing.get('version')==VERSION and existing.get('source_sha256')==digest and existing.get('threshold')==args.threshold and existing.get('weights')==weights:
                    result=existing
        except (OSError,ValueError): digest=None
        if result is None:
            fd,tmp=tempfile.mkstemp(dir=args.output,prefix='.worker-',suffix='.json');os.close(fd);os.unlink(tmp)
            command=[sys.executable,'-m','biohack.stage4_batch','--worker-image',str(source),'--worker-output',tmp,'--threshold',str(args.threshold),'--weights',*[str(v) for v in args.weights]]
            proc=subprocess.Popen(command,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True,start_new_session=True)
            try:
                _,stderr=proc.communicate(timeout=args.timeout)
                if proc.returncode != 0: raise RuntimeError(f'worker exit {proc.returncode}: {stderr[-500:]}')
                result=json.loads(Path(tmp).read_text())
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid,signal.SIGKILL);proc.communicate()
                result={'version':VERSION,'image':name,'spectrum_id':Path(name).stem,'status':'C',
                        'reason':f'time limit of {args.timeout:g}s exceeded','failure_stage':'timeout','peaks':[],'hypotheses':[]}
            except (OSError,RuntimeError,ValueError) as error:
                result={'version':VERSION,'image':name,'spectrum_id':Path(name).stem,'status':'C',
                        'reason':str(error),'failure_stage':'worker','peaks':[],'hypotheses':[]}
            finally:
                if os.path.exists(tmp):os.unlink(tmp)
            result['source_sha256']=digest;result['threshold']=args.threshold;result['weights']=weights;save_atomic(output,result)
        return result
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures={pool.submit(run_one,name):name for name in names}
        for i,future in enumerate(as_completed(futures),1):
            name=futures[future]
            try:
                result=future.result()
            except Exception as error:
                result={'status':'C','reason':f'checkpoint/worker error: {error}'}
            status=result.get('status','C');totals[status]=totals.get(status,0)+1
            elapsed=time.perf_counter()-start;eta=elapsed/i*(len(names)-i)
            print(f'[{i}/{len(names)}] {name}: {status}; A={totals["A"]} B={totals["B"]} C={totals["C"]}; '
                  f'elapsed={elapsed:.1f}s ETA={eta:.1f}s; {result.get("reason","")}',flush=True)
    print(f'Completed {len(names)}; checkpoints: {args.output.resolve()}',flush=True)


if __name__=='__main__':main()
