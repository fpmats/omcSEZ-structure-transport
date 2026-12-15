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

E = [f for f in iglob('../OmcE/*.npy', recursive=True) if os.path.isfile(f)]
if not E:
    raise SystemExit('No trajectories (*.npy) found: they are not part of the repository (~2.5 TB). '
                     'The CSV files this script writes are already provided; nothing was overwritten.')

E_ = [i for i in E if '_250.0_6.25_' in i]

fraction=0.90

E_D = []
for file in tqdm(E_):
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    E_D.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])


E_D.sort()
E_D = np.array(E_D)

np.savetxt('E_raw.csv',E_D,fmt='%.12f',delimiter=',')
E = []
for i in np.unique(E_D[:,0]):
    subgroup = E_D[i==E_D[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    E.append([i,a,s,m])
E = np.array(E)

np.savetxt('E_filtered.csv',E,fmt='%.12f',delimiter=',')
exit()

