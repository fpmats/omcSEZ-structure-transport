import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from glob import iglob
import os
import mod_conduct
from tqdm import tqdm

E = [f for f in iglob('../OmcE/*.npy', recursive=True) if os.path.isfile(f)]
S = [f for f in iglob('../OmcS/*.npy', recursive=True) if os.path.isfile(f)]
Z = [f for f in iglob('../OmcZ/*.npy', recursive=True) if os.path.isfile(f)]
if not E or not S or not Z:
    raise SystemExit('No trajectories (*.npy) found: they are not part of the repository (~2.5 TB). '
                     'The CSV files this script writes are already provided; nothing was overwritten.')

E_ = [i for i in E if '_0.0_0.1_' in i]
S_ = [i for i in S if '_0.0_0.1_' in i]
Z_ = [i for i in Z if '_0.0_0.1_' in i]

fraction=0.90

E_D = []
for file in tqdm(E_):
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    E_D.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])

S_D = []
for file in tqdm(S_):
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    S_D.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])

Z_D = []
for file in tqdm(Z_):
    gamma = file.split("_")[1]
    msds = np.load(file)[:,-1]
    Z_D.append([float(gamma),mod_conduct.diff_coefficient(start=int(fraction*len(msds)),stop=len(msds)-1,spread_list=msds,delta=0.001)])

E_D.sort()
S_D.sort()
Z_D.sort()
E_D = np.array(E_D)
S_D = np.array(S_D)
Z_D = np.array(Z_D)

np.savetxt('E_raw_no_rand.csv',E_D,fmt='%.12f',delimiter=',')
np.savetxt('S_raw_no_rand.csv',S_D,fmt='%.12f',delimiter=',')
np.savetxt('Z_raw_no_rand.csv',Z_D,fmt='%.12f',delimiter=',')
E = []
for i in np.unique(E_D[:,0]):
    subgroup = E_D[i==E_D[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    E.append([i,a,s,m])

S = []
for i in np.unique(S_D[:,0]):
    subgroup = S_D[i==S_D[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    S.append([i,a,s,m])

Z = []
for i in np.unique(Z_D[:,0]):
    subgroup = Z_D[i==Z_D[:,0]]
    a = np.mean(subgroup[:,1],axis=0)
    s = np.std(subgroup[:,1],axis=0)
    m = np.median(subgroup[:,1],axis=0)
    Z.append([i,a,s,m])

E = np.array(E)
S = np.array(S)
Z = np.array(Z)

np.savetxt('E_filtered_no_rand.csv',E,fmt='%.12f',delimiter=',')
np.savetxt('S_filtered_no_rand.csv',S,fmt='%.12f',delimiter=',')
np.savetxt('Z_filtered_no_rand.csv',Z,fmt='%.12f',delimiter=',')

exit()

