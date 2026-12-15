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

Z = [f for f in iglob('../OmcZ/*.npy', recursive=True) if os.path.isfile(f)]
if not Z:
    raise SystemExit('No trajectories (*.npy) found: they are not part of the repository (~2.5 TB). '
                     'The CSV files this script writes are already provided; nothing was overwritten.')
Z_ = [i for i in Z if '_250.0_6.25_' in i]

fraction=0.90

Z_D = []
for file in tqdm(Z_):
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    Z_D.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])
Z_D.sort()
Z_D = np.array(Z_D)
np.savetxt('Z_raw.csv',Z_D,fmt='%.12f',delimiter=',')
Z = []
for i in np.unique(Z_D[:,0]):
    subgroup = Z_D[i==Z_D[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    Z.append([i,a,s,m])
Z = np.array(Z)

np.savetxt('Z_filtered.csv',Z,fmt='%.12f',delimiter=',')

exit()
