import numpy as np
import mod_conduct
from glob import iglob
import os

outputs = [f for f in iglob('./*_0.0_0.005_0.npy', recursive=True) if os.path.isfile(f)]
if not outputs:
    raise SystemExit('No trajectories (*.npy) found: they are not part of the repository (~2.5 TB). '
                     'The CSV files this script writes are already provided; nothing was overwritten.')
b = [i for i in outputs if 'OmcZ' in i]
s = [i for i in outputs if 'short' in i]
l = [i for i in outputs if 'long' in i]

fraction=0.90
bd = []
for file in b:
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    bd.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])
sd = []
for file in s:
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    sd.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])
ld = []
for file in l:
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    ld.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])

bd.sort()
ld.sort()
sd.sort()

bd = np.array(bd,dtype=np.float64)
ld = np.array(ld,dtype=np.float64)
sd = np.array(sd,dtype=np.float64)

np.savetxt('both_paths_raw.csv',bd,fmt='%.12f',delimiter=',')
np.savetxt('long_path_raw.csv',ld,fmt='%.12f',delimiter=',')
np.savetxt('short_path_raw.csv',sd,fmt='%.12f',delimiter=',')

b_D, l_D ,s_D = [],[],[]
for i in np.unique(bd[:,0]):
    subgroup = bd[i==bd[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    b_D.append([i,a,s,m])
b_D = np.array(b_D,dtype=np.float64)
np.savetxt('both_paths_filtered.csv',b_D,fmt='%.12f',delimiter=',')

for i in np.unique(ld[:,0]):
    subgroup = ld[i==ld[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    l_D.append([i,a,s,m])
l_D = np.array(l_D,dtype=np.float64)
np.savetxt('long_path_filtered.csv',l_D,fmt='%.12f',delimiter=',')

for i in np.unique(sd[:,0]):
    subgroup = sd[i==sd[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    s_D.append([i,a,s,m])
s_D = np.array(s_D,dtype=np.float64)
np.savetxt('short_path_filtered.csv',s_D,fmt='%.12f',delimiter=',')

