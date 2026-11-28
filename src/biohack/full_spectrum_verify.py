"""Verify selected three-peak candidates against original MGF spectra locally.

The compressed reference has no original identifiers. We reproduce the
compression's zero-based row ordering and verify each selected row against the
SMILES and three-peak signature before accepting an MGF block. When provenance
or metadata are missing, they are reported as unavailable rather than invented.
"""
from __future__ import annotations

import argparse
import csv
import heapq
import json
import math
import os
from pathlib import Path

from biohack.single_reference_match import read_spectra


def read_selected_reference_spectra(mgf_path: Path, expected: dict[int, dict]) -> tuple[dict[int, dict], dict[int, str]]:
    """Stream MGF once, returning only selected compressed rows with validated signatures."""
    remaining=set(expected); found={}; errors={}; compressed_index=0
    inside=False; smiles=''; peaks=[]; metadata={}
    with mgf_path.open(encoding='utf-8',errors='replace') as stream:
        for line in stream:
            text=line.strip()
            if text.upper()=='BEGIN IONS':
                inside=True;smiles='';peaks=[];metadata={};continue
            if not inside: continue
            if text.upper()=='END IONS':
                inside=False
                if smiles and len(peaks)>=3:
                    if compressed_index in remaining:
                        request=expected[compressed_index]
                        top=heapq.nlargest(3, ((intensity,mz) for mz,intensity in peaks))
                        maximum=top[0][0]
                        signature=[(mz,round(intensity/maximum*100,4)) for intensity,mz in top]
                        want=request.get('reference_peaks',[])
                        valid=(smiles==request.get('smiles') and len(want)==3 and
                               all(abs(float(a[0])-float(b[0]))<1e-7 and
                                   abs(float(a[1])-float(b[1]))<0.000051
                                   for a,b in zip(signature,want)))
                        if valid:
                            found[compressed_index]={'smiles':smiles,'peaks':peaks,'metadata':metadata}
                        else:
                            errors[compressed_index]='reference row signature or SMILES mismatch; MGF/CSV provenance unverified'
                        remaining.remove(compressed_index)
                    compressed_index+=1
                    if not remaining: break
                continue
            if '=' in text:
                key,value=text.split('=',1);key=key.strip().upper();value=value.strip()
                if key=='SMILES':smiles=value
                if key in {'TITLE','PEPMASS','CHARGE','IONMODE','ADDUCT','PRECURSOR_MZ','PRECURSORMZ'}:
                    metadata[key]=value
                continue
            words=text.split()
            if len(words)<2:continue
            try: mz,intensity=float(words[0]),float(words[1])
            except ValueError:continue
            if math.isfinite(mz) and math.isfinite(intensity) and mz>0 and intensity>0:
                peaks.append((mz,intensity))
    for index in remaining: errors[index]='reference row not found in the original MGF'
    return found,errors


def _hungarian_max(weights: list[list[float]]) -> list[int]:
    """Exact max-weight assignment for rectangular rows<=columns, returning column indices."""
    n=len(weights)
    if not n:return []
    m=len(weights[0]); u=[0.]*(n+1);v=[0.]*(m+1);p=[0]*(m+1);way=[0]*(m+1)
    for i in range(1,n+1):
        p[0]=i;j0=0;minv=[math.inf]*(m+1);used=[False]*(m+1)
        while True:
            used[j0]=True;i0=p[j0];delta=math.inf;j1=0
            for j in range(1,m+1):
                if not used[j]:
                    cur=-weights[i0-1][j-1]-u[i0]-v[j]
                    if cur<minv[j]:minv[j]=cur;way[j]=j0
                    if minv[j]<delta:delta=minv[j];j1=j
            for j in range(m+1):
                if used[j]:u[p[j]]+=delta;v[j]-=delta
                else:minv[j]-=delta
            j0=j1
            if p[j0]==0:break
        while True:
            j1=way[j0];p[j0]=p[j1];j0=j1
            if j0==0:break
    assignment=[-1]*n
    for j in range(1,m+1):
        if p[j]:assignment[p[j]-1]=j-1
    return assignment


def full_cosine(reference: list[tuple[float,float]], experimental: list[tuple[float,float]], tolerance:float=.1) -> dict:
    """Maximum-dot one-to-one peak alignment; all peaks remain in vector norms."""
    if not math.isfinite(tolerance) or tolerance<0:raise ValueError('invalid mass tolerance')
    if any(not math.isfinite(m) or m<=0 or not math.isfinite(i) or i<=0 for m,i in reference):
        raise ValueError('reference peaks must be finite and positive')
    if any(not math.isfinite(m) or m<=0 or not math.isfinite(i) or i<0 for m,i in experimental):
        raise ValueError('experimental peaks must be finite, mass positive, intensity nonnegative')
    if not reference or not experimental: return {'cosine_percent':0.,'matched_peaks':0,'reference_coverage':0.,'experimental_coverage':0.}
    # Rows use the smaller spectrum; dummy zero columns permit unmatched peaks.
    rows,cols=(reference,experimental) if len(reference)<=len(experimental) else (experimental,reference)
    weights=[[ri*ci if abs(rm-cm)<=tolerance else 0. for cm,ci in cols] + [0.]*len(rows) for rm,ri in rows]
    assignment=_hungarian_max(weights)
    matched=[weights[i][j] for i,j in enumerate(assignment) if j<len(cols) and weights[i][j]>0]
    denom=math.hypot(*(p[1] for p in reference))*math.hypot(*(p[1] for p in experimental))
    score=100*sum(matched)/denom if denom else 0.
    return {'cosine_percent':min(100.,score),'matched_peaks':len(matched),
            'reference_coverage':len(matched)/len(reference),'experimental_coverage':len(matched)/len(experimental)}


def select_candidates(path:Path,tolerance:str='0.1',limit:int=20) -> list[dict]:
    data=json.loads(path.read_text(encoding='utf-8'))
    spectra=data['tolerances'][tolerance]
    selected=[]
    for spectrum_id,candidates in spectra.items():
        if not candidates:continue
        candidate=dict(candidates[0]);candidate['spectrum_id']=spectrum_id
        selected.append(candidate)
    selected.sort(key=lambda c:(-float(c['similarity_percent']), c['spectrum_id']))
    return selected[:limit]


def verify(screening:Path,mgf:Path,experimental_csv:Path,output:Path,*,tolerance:float=.1,limit:int=20,
           precursor_metadata:Path|None=None) -> dict:
    """Verify top screening candidates, writing one row per selected spectrum."""
    if limit<1:raise ValueError('limit must be positive')
    destination=output.resolve()
    if not any((Path.cwd()/p).resolve() in destination.parents for p in ('cache','outputs','data')):
        raise ValueError('output must be inside local private cache/, outputs/ or data/')
    if destination.exists():raise FileExistsError('output already exists')
    candidates=select_candidates(screening,format(tolerance,'g'),limit)
    if not candidates:raise ValueError('screening has no candidate spectra')
    expected={}
    for item in candidates:
        idx=int(item['reference_row'])
        if idx in expected and (expected[idx]['smiles']!=item['smiles'] or expected[idx]['reference_peaks']!=item['reference_peaks']):
            raise ValueError('conflicting signatures for the same compressed reference row')
        expected[idx]={'smiles':item['smiles'],'reference_peaks':item['reference_peaks']}
    references,errors=read_selected_reference_spectra(mgf,expected)
    spectra=read_spectra(experimental_csv)
    precursors={}
    if precursor_metadata:
        with precursor_metadata.open(newline='',encoding='utf-8-sig') as stream:
            for row in csv.DictReader(stream):
                if row.get('Spectrum ID') and row.get('precursor_mz'):
                    precursors[row['Spectrum ID']]=float(row['precursor_mz'])
    fields=['Spectrum ID','SMILES','Reference row','Screening similarity (%)','Full cosine (%)','Matched peaks',
            'Reference peak coverage','Experimental peak coverage','Reference precursor m/z','Experimental precursor m/z',
            'Precursor m/z difference','Reference charge','Reference polarity','Reference adduct','Reference title','Status']
    destination.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
    fd=os.open(destination,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
    written=[]
    with os.fdopen(fd,'w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
        for item in candidates:
            idx=int(item['reference_row']);sid=item['spectrum_id'];ref=references.get(idx)
            row={'Spectrum ID':sid,'SMILES':item['smiles'],'Reference row':idx,
                 'Screening similarity (%)':item['similarity_percent'],'Status':errors.get(idx,'unavailable experimental spectrum')}
            if ref and sid in spectra:
                score=full_cosine(ref['peaks'],spectra[sid],tolerance)
                row.update({'Full cosine (%)':score['cosine_percent'],'Matched peaks':score['matched_peaks'],
                            'Reference peak coverage':score['reference_coverage'],
                            'Experimental peak coverage':score['experimental_coverage'],
                            'Reference title':ref['metadata'].get('TITLE',''),
                            'Reference charge':ref['metadata'].get('CHARGE',''),
                            'Reference polarity':ref['metadata'].get('IONMODE',''),
                            'Reference adduct':ref['metadata'].get('ADDUCT',''),
                            'Status':'experimental comparison; no identification confirmed'})
                raw=ref['metadata'].get('PEPMASS') or ref['metadata'].get('PRECURSOR_MZ') or ref['metadata'].get('PRECURSORMZ')
                if raw:
                    try:
                        mass=float(raw.split()[0]);row['Reference precursor m/z']=mass
                        if sid in precursors:
                            row['Experimental precursor m/z']=precursors[sid]
                            row['Precursor m/z difference']=precursors[sid]-mass
                    except (ValueError,IndexError):pass
            writer.writerow(row);written.append(row)
    return {'selected':len(candidates),'verified':sum(bool(row.get('Full cosine (%)') is not None) for row in written),
            'unresolved_reference_rows':len(errors),'output':str(destination)}


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('screening',type=Path)
    parser.add_argument('--mgf',type=Path,default=Path('data/ms_database/library.mgf'))
    parser.add_argument('--spectra',type=Path,default=Path('cache/stage5_results/experimental_combined_v2/combined_spectra.csv'))
    parser.add_argument('--output',type=Path,default=Path('cache/full_spectrum_verification/top_candidates.csv'))
    parser.add_argument('--tolerance',type=float,default=.1)
    parser.add_argument('--top',type=int,default=20)
    parser.add_argument('--precursors',type=Path,help='optional CSV with Spectrum ID and precursor_mz')
    args=parser.parse_args()
    try:result=verify(args.screening,args.mgf,args.spectra,args.output,tolerance=args.tolerance,limit=args.top,precursor_metadata=args.precursors)
    except (OSError,ValueError,KeyError,TypeError,csv.Error) as exc:parser.exit(2,f'Error: {exc}\n')
    print(f"Selected: {result['selected']}; full-spectrum comparisons: {result['verified']}; unresolved reference rows: {result['unresolved_reference_rows']}")
    print(f"Private output: {result['output']}")
    print('Experimental comparison only; absent precursor metadata is left blank, and no identification is confirmed.')


if __name__=='__main__':main()
