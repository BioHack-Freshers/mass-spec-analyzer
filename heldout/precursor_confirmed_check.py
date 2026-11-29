"""For spectra whose precursor was printed (not inferred), split library calls by whether the
called molecule fits the printed precursor under a common adduct, and whether a second reading
(a peak at that mass, or the printed formula) confirms the precursor was read right.

    python heldout/precursor_confirmed_check.py <repo root>
"""
import csv, sys, re, os
from collections import Counter
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
from rdkit.Chem.Descriptors import ExactMolWt
B=sys.argv[1]
sys.path.insert(0,os.path.join(B,"src"))
from biohack.spectra import read_mgf
sp={s.title:s for s in read_mgf(B+"/submission_files/spectra.mgf")}
aud={r['spectrum_id']:r for r in csv.DictReader(open(B+"/results/audit.csv"))}
P=1.007276
pos=[P,22.989218,18.033823,38.963158,P-18.010565,P-2*18.010565,P-17.026549]
neg=[-P,34.969402,44.998201,59.013851,-P-18.010565]
mono={'C':12.0,'H':1.0078250319,'N':14.0030740052,'O':15.9949146221,'S':31.97207069,'P':30.97376151,'Cl':34.96885271,'Br':78.9183376,'F':18.99840320,'I':126.904468}
def fmass(f):
    m=0
    for el,n in re.findall(r'([A-Z][a-z]?)(\d*)',f):
        if el not in mono: return None
        m+=mono[el]*(int(n) if n else 1)
    return m
c=Counter()
for sid,s in sp.items():
    a=aud.get(sid)
    if not a or a['source']!='library' or not a['smiles']: continue
    pm=s.precursor
    if pm is None or (len(s.mz) and abs(pm-s.mz.max())<1e-6): continue
    m=Chem.MolFromSmiles(a['smiles']); M=ExactMolWt(m); pol=s.polarity
    ad = pos if pol=='positive' else neg if pol=='negative' else pos+neg
    ok=min(abs(M+d-pm) for d in ad)<=0.02
    # independent confirmation that the printed precursor was READ right
    conf=[]
    if len(s.mz) and min(abs(s.mz-pm))<=0.02: conf.append('peak')
    f=s.meta.get('FORMULA')
    if f and fmass(f) and min(abs(fmass(f)+d-pm) for d in ad)<=0.02: conf.append('formula')
    c[( 'call fits' if ok else 'call CONTRADICTS', 'precursor confirmed by '+'+'.join(conf) if conf else 'precursor unconfirmed')]+=1
for k,v in sorted(c.items()): print(v,k)
