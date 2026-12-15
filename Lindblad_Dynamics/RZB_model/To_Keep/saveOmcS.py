import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from glob import iglob
import os
import mod_conduct
from tqdm import tqdm

mpl.rcParams["font.weight"] = "bold"
mpl.rcParams["axes.labelweight"] = "bold"
plt.rcParams['font.size'] =  30
plt.rcParams['axes.linewidth'] = 3

S = [f for f in iglob('../OmcS/*.npy', recursive=True) if os.path.isfile(f)]
if not S:
    raise SystemExit('No trajectories (*.npy) found: they are not part of the repository (~2.5 TB). '
                     'The CSV files this script writes are already provided; nothing was overwritten.')

S_ = [i for i in S if '_250.0_6.25_' in i]

fraction=0.90

S_D = []
for file in tqdm(S_):
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    S_D.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])

S_D.sort()
S_D = np.array(S_D)

np.savetxt('S_raw.csv',S_D,fmt='%.12f',delimiter=',')
S = []
for i in np.unique(S_D[:,0]):
    subgroup = S_D[i==S_D[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    S.append([i,a,s,m])
S = np.array(S)
np.savetxt('S_filtered.csv',S,fmt='%.12f',delimiter=',')

exit()
