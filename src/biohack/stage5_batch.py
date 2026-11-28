"""Resume Stage 5 missing-Y recovery; all outputs stay in private cache."""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

from biohack.batch_recovery import sha256
from biohack.stage4_batch import save_atomic
from biohack.stage5_intensity import MISSING_AXIS_REASONS, process_cached


def process_one(image: Path, previous: dict) -> dict:
    start=time.perf_counter()
    try:
        result=process_cached(image,previous)
    except Exception as e:
        result={'image':image.name,'spectrum_id':image.stem,'status':'C','peaks':[],
                'reason':f'{type(e).__name__}: {e}', 'failure_stage':'stage5',
                'hypotheses':previous.get('hypotheses',[]),
                'score':previous.get('score'), 'score_margin':previous.get('score_margin'),
                'measurement_confidence':'unresolved',
                'linearity':'unknown', 'baseline_assumption':'unknown'}
    result['elapsed_seconds']=time.perf_counter()-start
    result['source_sha256']=previous.get('source_sha256')
    result['stage5_version']=1
    return result


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--timeout',type=float,default=45.)
    parser.add_argument('--worker-image',type=Path,help=argparse.SUPPRESS)
    parser.add_argument('--worker-output',type=Path,help=argparse.SUPPRESS)
    args=parser.parse_args()
    stage4=Path('cache/stage4_batch/images');output=Path('cache/stage5_batch/images')
    if args.worker_image:
        previous=json.loads((stage4/(args.worker_image.name+'.json')).read_text())
        save_atomic(args.worker_output,process_one(args.worker_image,previous))
        return
    if not 1<=args.jobs<=3 or args.timeout<=0: parser.error('jobs must be 1–3 and timeout positive')
    output.mkdir(parents=True,exist_ok=True,mode=0o700)
    files=[]
    for path in sorted(stage4.glob('*.json')):
        prev=json.loads(path.read_text())
        if prev.get('reason') in MISSING_AXIS_REASONS: files.append(path)
    totals={'B':0,'C':0}; start=time.perf_counter()
    def process(path):
        previous=json.loads(path.read_text());name=previous['image']; image=Path('data/spectra_images')/name
        destination=output/(name+'.json')
        if destination.exists():
            try:
                old=json.loads(destination.read_text())
                if old.get('stage5_version')==1 and old.get('source_sha256')==previous.get('source_sha256')==sha256(image):
                    return old
            except (OSError, ValueError): pass
        fd,tmp=tempfile.mkstemp(dir=output,prefix='.worker-',suffix='.json');os.close(fd);os.unlink(tmp)
        command=[sys.executable,'-m','biohack.stage5_batch','--worker-image',str(image),'--worker-output',tmp]
        proc=subprocess.Popen(command,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True,start_new_session=True)
        try:
            _,stderr=proc.communicate(timeout=args.timeout)
            if proc.returncode: raise RuntimeError(f'worker exited {proc.returncode}: {stderr[-300:]}')
            result=json.loads(Path(tmp).read_text())
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid,signal.SIGKILL);proc.communicate()
            result={'image':name,'spectrum_id':image.stem,'status':'C','peaks':[],
                    'reason':f'processing timed out after {args.timeout:g} seconds'}
        except (OSError,ValueError,RuntimeError) as error:
            result={'image':name,'spectrum_id':image.stem,'status':'C','peaks':[],
                    'reason':str(error)}
        finally:
            if os.path.exists(tmp):os.unlink(tmp)
        result['stage5_version']=1;result['source_sha256']=previous.get('source_sha256')
        save_atomic(destination,result)
        return result
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures={pool.submit(process,path):path for path in files}
        for index,future in enumerate(as_completed(futures),1):
            path=futures[future]
            try: record=future.result()
            except Exception as error:
                # Persist checkpoint failures too, so every input is accounted for.
                record={'image':path.name.removesuffix('.json'),'status':'C','peaks':[],
                        'reason':f'checkpoint error: {error}', 'stage5_version':1}
                save_atomic(output/path.name,record)
            status=record.get('status','C');totals[status]=totals.get(status,0)+1
            elapsed=time.perf_counter()-start;eta=elapsed/index*(len(files)-index)
            print(f'[{index}/{len(files)}] {record["image"]}: {status}; '
                  f'B={totals["B"]}, unresolved={totals["C"]}; '
                  f'elapsed={elapsed:.1f}s ETA={eta:.1f}s; {record.get("reason", "")}',flush=True)
    print(f'Completed {len(files)} cases; outputs: {output.resolve()}',flush=True)


if __name__=='__main__':main()
