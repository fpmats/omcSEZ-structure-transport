#!/usr/bin/env python
import sys, numpy as np, pandas as pd
from pathlib import Path
REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
sys.path.insert(0, str(REPO / 'Post-processing_DFT' / 'geometry_characterization'))
import heme_geometry as hg
sys.path.insert(0, "."); from heme_runs import RUNS
D = str(RUNS[("OmcE", "303D")])
N=111; n3=3*N
M=np.zeros((n3,n3))
for l in open(D+'/vib_normal_modes'):
    if not l.strip() or l.startswith('$'): continue
    i,j=int(l[0:3]),int(l[3:5]); v=[float(l[k:k+15]) for k in range(5,len(l.rstrip()),15)]
    M[i-1,(j-1)*5:(j-1)*5+len(v)]=v
xyz=np.array([[float(x) for x in l.split()[:3]] for l in open(D+'/coord').read().split('$coord')[1].split('$')[0].splitlines()[1:] if l.strip()])
ng=hg.load_ng(hg.NG_FILES['OmcE']); jx,atoms,_=hg.heme_atoms(ng,'303D','fe3_minimum_energy')
assert np.abs(jx-xyz).max()<1e-6
mass={'h':1.008,'c':12.011,'n':14.007,'s':32.06,'fe':55.845}
m=np.array([mass[a['element']] for a in atoms])
def grp(a):
    r,t=a['resname'],a['atomtype']
    if r=='CYC': return 'Cys'
    if r=='HSD':
        if t in('ND1','CG','CE1','NE2','CD2'): return 'His ring'
        if t in('HE1','HD2'): return 'His C-H'
        if t=='HD1': return 'His N-H'
        return 'His stub'
    if t=='FE': return 'Fe'
    if t in('NA','NB','NC','ND'): return 'pyrrole N'
    if t[:2] in('C1','C4'): return 'C_alpha'
    if t[:2] in('C2','C3'): return 'C_beta'
    if t in('CHA','CHB','CHC','CHD'): return 'C_meso'
    if t in('HA','HB','HC','HD'): return 'H_meso'
    if t.startswith('CM') or t.startswith('HM'): return 'methyl'
    if t[:3] in('CAB','HAB','CBB','HBB','CAC','HAC','CBC','HBC'): return 'thioether'
    return 'propionate stub'   # CAA, CAD and their 'none' caps
G=np.array([grp(a) for a in atoms]); groups=list(dict.fromkeys(G))
modes=pd.read_csv('data/OmcE_303D_modes.csv')
f=modes.freq.values; I=modes.ir_kmmol.values
comp=np.zeros((n3,len(groups)))
for k in range(n3):
    u=M[:,k].reshape(N,3); w=m*(u**2).sum(1); w=w/w.sum() if w.sum()>0 else w
    for gi,g in enumerate(groups): comp[k,gi]=w[G==g].sum()
PEAKS=[("1",380,480),("2",600,660),("3",720,790),("4",840,900),("5",940,1000),("6",1015,1135),("7",1140,1190),("7sh",1195,1230),("8",1260,1310),("9",1370,1410),("10",1440,1490),("11sh",1530,1565),("11",1566,1600),("12",1650,1760),("13",3030,3090),("14",3140,3200),("15",3290,3340),("16",3650,3710)]
for lab,lo,hi in PEAKS:
    s=(f>=lo)&(f<=hi)&(I>0); w=I[s]
    c=(comp[s]*w[:,None]).sum(0)/w.sum()
    top=np.argsort(c)[::-1][:4]
    k=np.where(s)[0][np.argmax(I[s])]
    print(f"{lab:>4} {lo}-{hi}: n={s.sum():2d} strongest {f[k]:.0f} ({I[k]:.0f} km/mol) | "+", ".join(f"{groups[t]} {c[t]:.2f}" for t in top))
