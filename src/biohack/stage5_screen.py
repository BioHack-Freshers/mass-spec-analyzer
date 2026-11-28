"""Screen preliminary Stage 5 results for explicit incompatible scale text.

This local OCR check does not establish linearity or a zero baseline. Results
are stored independently of the Stage 5 checkpoints and remain preliminary.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time
from PIL import Image
from biohack.batch_recovery import sha256
from biohack.stage4_batch import save_atomic


def explicit_scale_evidence(text: str) -> str | None:
    """Return an incompatibility reason for explicit text, never raw OCR."""
    text=text.lower()
    if re.search(r'(?<![a-z])(log(?:arithmic|arithm|10|2)?|ln)(?![a-z])',text):
        return 'possible logarithmic intensity label requires review'
    if re.search(r'\bnon[\s-]*zero\s+(?:intensity\s+)?(?:baseline|origin)\b|\b(?:baseline|origin)\s+(?:is\s+)?non[\s-]*zero\b',text):
        return 'explicit nonzero baseline or origin requires review'
    # Only a number explicitly described as the baseline/offset constitutes
    # evidence. A bare numeric tick label is not sufficient without a tick.
    number=r'([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)'
    match=re.search(r'\b(?:baseline|baseline\s+offset|zero\s+level)\s*(?:=|:|at|is)\s*'+number,text)
    if match and abs(float(match.group(1)))>1e-12:
        return 'explicit nonzero baseline value requires review'
    return None


def screen(record: dict) -> dict:
    item=dict(record)
    if item.get('status')!='B': return item
    image=Path('data/spectra_images') / item['image']
    if sha256(image)!=item.get('source_sha256'):
        raise ValueError('source image fingerprint does not match cached measurement')
    peaks=item.get('peaks') or []
    if not peaks: raise ValueError('no candidate peak coordinates available')
    with Image.open(image) as src:
        right=min(src.width,max(80,int(min(float(p['bottom_x']) for p in peaks)+src.width*.05)))
        crop=src.crop((0,0,right,src.height)).convert('L')
    with tempfile.TemporaryDirectory(dir='cache') as folder:
        p=Path(folder)/'scale.png';crop.save(p)
        completed=subprocess.run(['tesseract',str(p),'stdout','--psm','11'],
                                 text=True,capture_output=True,check=True,timeout=10)
    reason=explicit_scale_evidence(completed.stdout)
    item['intensity_assumptions']=['linear intensity scale assumed, not independently verified',
                                   'zero-intensity baseline assumed, not numerically assessed']
    item['scale_evidence']={'screen':'local OCR left margin for explicit log and nonzero-baseline text',
                            'result':reason or 'no explicit incompatible label detected',
                            'limitations':'OCR can miss labels; numeric baseline not verified from tick evidence'}
    if reason:
        item['status']='C';item['reason']=reason;item['peaks']=[]
        item['measurement_confidence']='unresolved'
    item['screening_version']=1
    return item


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=3)
    args=parser.parse_args()
    if not 1<=args.jobs<=3: parser.error('jobs must be between 1 and 3')
    source=Path('cache/stage5_batch/images');dest=Path('cache/stage5_screened/images')
    if not source.is_dir(): parser.error('Stage 5 checkpoints are unavailable')
    dest.mkdir(parents=True,exist_ok=True,mode=0o700)
    files=sorted(source.glob('*.json')); start=time.perf_counter(); counts={'B':0,'C':0}
    def run(path):
        prior=json.loads(path.read_text());out=dest/path.name
        if out.exists():
            try:
                previous=json.loads(out.read_text())
                if previous.get('screening_version')==1 and previous.get('source_sha256')==prior.get('source_sha256'):
                    return previous
            except (OSError,ValueError): pass
        try: result=screen(prior)
        except Exception as e:
            result={**prior,'status':'C','peaks':[],'reason':f'scale text screen failed: {type(e).__name__}: {e}',
                    'measurement_confidence':'unresolved','screening_version':1}
        result['screening_version']=1;save_atomic(out,result);return result
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending={pool.submit(run,p):p for p in files}
        for index,future in enumerate(as_completed(pending),1):
            try: result=future.result()
            except Exception as e:
                p=pending[future];result={'image':p.name.removesuffix('.json'),'status':'C','peaks':[],
                                         'reason':f'checkpoint error: {e}','screening_version':1}
                save_atomic(dest/p.name,result)
            status=result.get('status','C');counts[status]=counts.get(status,0)+1
            elapsed=time.perf_counter()-start
            print(f'[{index}/{len(files)}] {result.get("image")}: {status}; B={counts["B"]}, C={counts["C"]}; '
                  f'elapsed={elapsed:.1f}s ETA={elapsed/index*(len(files)-index):.1f}s',flush=True)
    print(f'Completed {len(files)} checkpoints; outputs: {dest.resolve()}')

if __name__=='__main__': main()
