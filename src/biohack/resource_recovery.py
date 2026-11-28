"""Attempt resource-limited images using full-resolution strips and disk mask.

The OCR and candidate checks are experimental. Results, when available, are
preliminary and carry explicit assumptions. Resource caps produce C outcomes.
"""
from __future__ import annotations

import argparse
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

from biohack.batch_recovery import sha256
from biohack.ocr_recovery import recover_calibration
from biohack.resource_regions import detect_endpoint_baselines_striped, temporary_binary_mask
from biohack.stage4_batch import save_atomic
from biohack.stage4_ranking import rank_baselines
from biohack.stage5_intensity import check_scale_evidence, normalize_segments


def resource_one(image: Path, threshold: float = 20.0) -> dict:
    start = time.perf_counter()
    result = {'version': 1, 'image': image.name, 'spectrum_id': image.stem,
              'status': 'C', 'reason': 'not processed', 'hypotheses': [],
              'peaks': [], 'measurement_confidence': 'unresolved',
              'method': 'resource_limited_full_resolution_strips'}
    stage = 'load'
    try:
        result['source_sha256'] = sha256(image)
        result['threshold'] = float(threshold)
        with Image.open(image) as rgb:
            stage = 'strip geometry'
            segments, hypotheses, metadata = detect_endpoint_baselines_striped(rgb, threshold=threshold)
            result['resource_metadata'] = metadata
            result['segment_count'] = len(segments)
            if not hypotheses: raise ValueError('no distributed endpoint baseline hypotheses')
            if len(hypotheses) > 8: raise ValueError('more than eight hypotheses; panels ambiguous')
            ranked = rank_baselines(hypotheses, segments, (rgb.height, rgb.width))
            result['hypotheses'] = ranked
            stage = 'tick-anchored mass calibration'
            fits, failures = [], []
            with temporary_binary_mask(rgb, threshold=threshold) as mask:
                for index, hyp in enumerate(ranked):
                    selected = [segments[i] for i in hyp['segment_indices']]
                    left = max(0, int(min(s['bottom_x'] for s in selected) - rgb.width * .08))
                    right = min(rgb.width - 1, int(max(s['bottom_x'] for s in selected) + rgb.width * .08))
                    slope, intercept = hyp['slope'], hyp['intercept']
                    start_y, end_y = slope * left + intercept, slope * right + intercept
                    angle = math.atan(slope); c, s = math.cos(angle), math.sin(angle)
                    matrix = np.array([[c, s, 0], [-s, c, 0], [0., 0., 1.]])
                    # Keep the OCR area near the baseline, and reject very large
                    # crops rather than silently using downsampled coordinates.
                    top = max(0, int(min(start_y, end_y) - rgb.height * .025))
                    bottom = min(rgb.height, int(max(start_y, end_y) + max(35, rgb.height * .16)))
                    crop_left = max(0, left - int(rgb.width * .05))
                    crop_right = min(rgb.width, right + int(rgb.width * .05))
                    box = (crop_left, top, crop_right, bottom)
                    if (bottom-top)*(crop_right-crop_left) > 2_000_000:
                        failures.append({'hypothesis_index':index,'reason':'axis crop exceeds bounded OCR allocation'})
                        continue
                    try:
                        fit = recover_calibration(rgb, mask, box, start_y, left, right,
                                                  matrix, baseline_slope=slope)
                        fits.append((hyp, fit))
                    except (ValueError, OSError, subprocess.SubprocessError) as e:
                        failures.append({'hypothesis_index':index, 'reason':str(e)})
                result['calibration_failures'] = failures
                if len(fits) != 1: raise ValueError('no unique tick-anchored mass calibration')
                hyp, fit = fits[0]
                ticks = [{'x':p['tick_x'], 'y':p['tick_y'], 'mz':p['mz']} for p in fit['labels']]
                ranked = rank_baselines(hypotheses,segments,(rgb.height,rgb.width),tick_matches=ticks)
                result['hypotheses']=ranked
                best=ranked[0]; result['score']=best['score']; result['score_margin']=best['score_gap']
                if set(best['segment_indices']) != set(hyp['segment_indices']):
                    raise ValueError('mass labels and geometry disagree on baseline')
                if len(ranked)>1 and (best['score_gap'] is None or best['score_gap'] < .10):
                    raise ValueError('competing baseline hypotheses have similar scores')
                selected=[segments[i] for i in best['segment_indices'] if not segments[i].get('possible_border_or_axis')]
                if len(selected)<3: raise ValueError('fewer than three suitable peak candidates')
                for segment in selected:
                    x=round(segment['bottom_x']);y=round(best['slope']*x+best['intercept'])
                    if 0<=x<mask.shape[1] and y+8<mask.shape[0] and np.count_nonzero(mask[y+3:y+9,x])>=5:
                        raise ValueError('candidate passes through baseline; possible gridline')
                stage='intensity assumptions'
                evidence=check_scale_evidence(rgb,min(s['bottom_x'] for s in selected))
                result['peaks']=normalize_segments(selected,best,fit)
                if not result['peaks']: raise ValueError('no peak lies within labelled m/z range')
                result.update(status='B', reason='experimental; peak identity and panel require review',
                              calibration=fit, measurement_confidence='preliminary',
                              intensity_method='corrected peak-height normalisation',
                              linearity='assumed (not independently confirmed)',
                              baseline_assumption='zero-intensity baseline assumed',
                              scale_evidence=evidence, panel_boundary_confidence='unverified; single panel assumed',
                              warnings=['OCR screen does not prove linearity', 'strip boundaries and peak identities need review'])
    except Exception as error:
        result['failure_stage']=stage
        result['reason']=f'{type(error).__name__}: {error}'
    result['elapsed_seconds']=time.perf_counter()-start
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--image-dir',type=Path,default=Path('data/spectra_images'))
    parser.add_argument('--previous',type=Path,default=Path('cache/stage4_batch/images'))
    parser.add_argument('--output',type=Path,default=Path('cache/stage5_resource/images'))
    parser.add_argument('--timeout',type=float,default=90.)
    parser.add_argument('--worker-image',type=Path,help=argparse.SUPPRESS)
    parser.add_argument('--worker-output',type=Path,help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.worker_image:
        save_atomic(args.worker_output,resource_one(args.worker_image));return
    if args.timeout<=0 or not math.isfinite(args.timeout): parser.error('timeout must be positive')
    names=[]
    for f in sorted(args.previous.glob('*.json')):
        data=json.loads(f.read_text())
        if data.get('status')=='C' and ('pixel safety limit' in data.get('reason','')):
            name=data.get('image','')
            if Path(name).name != name or not name: parser.error('invalid image name in checkpoint')
            names.append(name)
    args.output.mkdir(parents=True,exist_ok=True,mode=0o700)
    for index,name in enumerate(names,1):
        source=args.image_dir/name;out=args.output/(name+'.json')
        try:
            digest=sha256(source)
        except OSError as error:
            result={'version':1,'image':name,'spectrum_id':Path(name).stem,'status':'C',
                    'peaks':[],'failure_stage':'load','reason':str(error)}
            save_atomic(out,result)
            print(f'[{index}/{len(names)}] {name}: C; {error}',flush=True)
            continue
        if out.exists():
            previous=json.loads(out.read_text())
            if previous.get('source_sha256')==digest and previous.get('version')==1:
                print(f'[{index}/{len(names)}] {name}: reused {previous["status"]}',flush=True);continue
        fd,tmp=tempfile.mkstemp(dir=args.output,prefix='.worker-',suffix='.json');os.close(fd);os.unlink(tmp)
        proc=subprocess.Popen([sys.executable,'-m','biohack.resource_recovery','--worker-image',str(source),
                               '--worker-output',tmp],start_new_session=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True)
        try:
            _,stderr=proc.communicate(timeout=args.timeout)
            if proc.returncode != 0: raise RuntimeError(f'worker exited {proc.returncode}: {stderr[-300:]}')
            result=json.loads(Path(tmp).read_text())
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid,signal.SIGKILL);proc.communicate()
            result={'version':1,'image':name,'spectrum_id':Path(name).stem,'status':'C','peaks':[],
                    'reason':f'resource fallback exceeded {args.timeout:g}s','failure_stage':'timeout'}
        except (OSError,ValueError,RuntimeError) as error:
            result={'version':1,'image':name,'spectrum_id':Path(name).stem,'status':'C','peaks':[],
                    'reason':str(error),'failure_stage':'worker'}
        finally:
            if os.path.exists(tmp):os.unlink(tmp)
        result['source_sha256']=digest; save_atomic(out,result)
        print(f'[{index}/{len(names)}] {name}: {result["status"]}; {result["reason"]}',flush=True)
    print(f'Completed {len(names)} resource-limited images; checkpoints {args.output.resolve()}')

if __name__=='__main__': main()
