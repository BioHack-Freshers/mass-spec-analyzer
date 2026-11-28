"""Preliminary intensities aligned to the original pipeline's cached candidates.

This conservative helper does not validate spectrum type or identity. It
recreates the previous candidate raster and requires exact association before
normalizing; ambiguous or potentially truncated scenes are rejected.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, tempfile, time
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
from biohack.danylo.binarize import load_mask
from biohack.danylo.geometry import transform_points
from biohack.danylo.peaks import find_peaks


def reconstruct_candidates(mask, geometry):
    if geometry.get('status') != 'estimated': raise ValueError('geometry not estimated')
    matrix=np.asarray(geometry['matrix'], dtype=float)
    y,x=np.nonzero(mask)
    if not len(x): raise ValueError('empty mask')
    points=np.rint(transform_points(np.column_stack((x,y)), matrix)).astype(int)
    shift=points.min(axis=0);points-=shift
    height,width=int(points[:,1].max())+1,int(points[:,0].max())+1
    if height*width>mask.size*4: raise ValueError('geometry expands image excessively')
    corrected=np.zeros((height,width),dtype=np.uint8);corrected[points[:,1],points[:,0]]=1
    del points,x,y
    rows=corrected.sum(axis=1); axis_row=int(np.argmax(rows))
    if rows[axis_row] < .2*width: raise ValueError('horizontal axis could not be detected')
    strong=np.flatnonzero(rows >= max(width*.25, rows[axis_row]*.70))
    if np.any(np.abs(strong-axis_row)>max(10,height*.10)):
        raise ValueError('multiple strong horizontal lines: stacked panels or gridlines possible')
    baseline=axis_row
    while baseline>0 and rows[baseline-1]>=rows[axis_row]*.9: baseline-=1
    axis_pixels=np.flatnonzero(corrected[axis_row]); left_edge,right=int(axis_pixels[0]),int(axis_pixels[-1])
    cols=corrected[:baseline,:].sum(axis=0)
    if cols.max() < .2*height: raise ValueError('vertical axis could not be detected')
    axis_x=int(np.argmax(cols));left=axis_x
    # A taller spectral stick must not silently become the y-axis.
    # Only consider the longest vertical run an axis when it coincides with
    # the left endpoint of the independently found horizontal axis.
    if abs(axis_x-left_edge) > max(5, int(width*.03)):
        raise ValueError('dominant vertical line is not at the plot edge; axis uncertain')
    while left+1<width and cols[left+1]>=cols[axis_x]*.9:left+=1
    if left<left_edge or left>=right-2: raise ValueError('estimated axes are inconsistent')
    axis_ys=np.flatnonzero(corrected[:baseline,axis_x])
    if not len(axis_ys): raise ValueError('vertical axis has no visible extent')
    top=int(axis_ys.min())
    peaks=find_peaks(corrected,left,top,right,baseline,min_height=12,max_gap=3)
    if len(peaks)<2: raise ValueError('fewer than two baseline-connected candidate peaks')
    # Reject peak runs at the top border, and obvious full-height grid lines.
    plot_height=baseline-top
    if plot_height<=0: raise ValueError('invalid plot bounds')
    for p in peaks:
        if p['tip_y_pixel'] <= top+max(2, int(plot_height*.01)):
            raise ValueError('candidate reaches upper plot boundary; possible gridline or truncation')
        # A continuous stroke through the baseline is a likely gridline, border or tick.
        xcol=p['x_pixel']; y0=min(height,axis_row+2); y1=min(height,y0+max(5,int(plot_height*.025)))
        if y1-y0>=5 and np.count_nonzero(corrected[y0:y1,xcol])>=.75*(y1-y0):
            raise ValueError('candidate crosses baseline; possible gridline')
        p['corrected_x']=float(p['x_pixel']+shift[0])
        p['plot_height']=plot_height
    return peaks


def intensity_rows(mask, geometry, detail, masses):
    peaks=reconstruct_candidates(mask, geometry)
    old=detail['candidate_coordinates'];cal=detail['calibration']
    old_x=[float(x['corrected_x']) for x in old]; new_x=[p['corrected_x'] for p in peaks]
    if len(old_x)!=len(new_x) or not np.allclose(old_x,new_x,atol=1e-8,rtol=0):
        raise ValueError('recreated peak coordinates differ from cached original candidates')
    slope=float(cal['slope_mz_per_pixel']); intercept=float(cal['intercept_mz'])
    if slope<=0 or not np.isfinite(slope+intercept): raise ValueError('invalid mass calibration')
    if len(cal.get('labels',[])) < 3: raise ValueError('fewer than three calibration labels')
    heights=[p['height_pixels'] for p in peaks];maximum=max(heights)
    if maximum<=0: raise ValueError('invalid peak heights')
    emitted=[];used=set()
    for mass in masses:
        hits=[i for i,p in enumerate(peaks) if cal['x_min']<=p['corrected_x']<=cal['x_max'] and abs(slope*p['corrected_x']+intercept-mass)<=.000051]
        if len(hits)!=1 or hits[0] in used: raise ValueError('original m/z could not be uniquely matched to a peak')
        i=hits[0];used.add(i);p=peaks[i]
        emitted.append({'mz':float(mass),'relative_intensity':100.0*p['height_pixels']/maximum,
                        'corrected_x':p['corrected_x'],'height_pixels':p['height_pixels'],
                        'confidence':'preliminary','intensity_method':'height_normalisation_all_candidate_runs'})
    if not emitted: raise ValueError('no original m/z rows')
    return emitted, {'candidate_count':len(peaks),'maximum_height_pixels':maximum,'mass_matches':len(emitted),'plot_height_pixels':peaks[0]['plot_height']}


def process(image,masses):
    folder=Path('cache/binarized_images')/image.name/'threshold_20'
    geometry=json.loads((folder/'geometry.json').read_text());detail=json.loads((folder/'calibration_details.json').read_text())
    h=hashlib.sha256()
    with image.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    if geometry.get('source_sha256')!=h.hexdigest():raise ValueError('image fingerprint missing or mismatched')
    mask,threshold=load_mask(folder/'binary_mask.npz')
    if threshold!=20:raise ValueError('unexpected threshold')
    peaks,diagnostics=intensity_rows(mask,geometry,detail,masses)
    return {'image':image.name,'spectrum_id':image.stem,'status':'preliminary','reason':'unverified peak identity, panel boundaries and intensity scale','peaks':peaks,'diagnostics':diagnostics}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--batch-csv',type=Path,default=Path('cache/mz_results/candidate_peaks_20261128_141017_340419.csv'));args=parser.parse_args()
    groups=defaultdict(list)
    with args.batch_csv.open(newline='') as stream:
        for row in csv.DictReader(stream):groups[row['image']].append(float(row['mz']))
    audit=Path('cache/original_intensity_audit/faedac439933eefa')
    def priority(name):
        try:return 0 if json.loads((audit/(name+'.json')).read_text()).get('status')=='review_required' else 1
        except (OSError,ValueError):return 1
    out=Path('cache/stage3_original_v2');out.mkdir(mode=0o700,parents=True,exist_ok=True)
    stats=Counter(); start=time.monotonic()
    for i,name in enumerate(sorted(groups,key=lambda n:(priority(n),n)),1):
        path=out/(name+'.json')
        if path.exists():
            try: result=json.loads(path.read_text())
            except (OSError,ValueError):result=None
        else:result=None
        if result is None:
            try:result=process(Path('data/spectra_images')/name,groups[name])
            except (ValueError,OSError,KeyError,TypeError,IndexError) as e:result={'image':name,'spectrum_id':Path(name).stem,'status':'unresolved','reason':str(e),'peaks':[]}
            fd,temp=tempfile.mkstemp(dir=out,prefix='.pending_',suffix='.json')
            with os.fdopen(fd,'w') as f:json.dump(result,f,allow_nan=False);f.flush();os.fsync(f.fileno())
            os.replace(temp,path)
        stats[result['status']]+=1
        print(f'[{i}/{len(groups)}] {name}: {result["status"]}; preliminary={stats["preliminary"]} unresolved={stats["unresolved"]} elapsed={time.monotonic()-start:.1f}s',flush=True)
    print('Complete:',dict(stats))

if __name__=='__main__':main()
