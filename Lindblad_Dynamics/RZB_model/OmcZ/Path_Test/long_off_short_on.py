import numpy as np
from tqdm import tqdm
import mod_conduct
import sys

### --- Parameter Definitions --- ###
OmcE = {'energies':[-17.60, 43.50, 6.37, -32.27,],
        'couplings':[[4.66, 13.72, 1.21]],
        'interchain':15.94,
        'distances':[8.539, 7.618, 8.469, 9.274],
        }
OmcS = {'energies':[16.94, 18.99, -37.09, 68.52, -37.69, -29.67],
        'couplings':[[9.65, 29.27, 3.15, 28.75, 6.13]],
        'interchain':8.13,
        'distances':[8.129, 8.591, 8.687, 8.377, 5.493, 7.385],
        }
OmcZ = {'energies':[15.57, 15.89, 3.73, -6.70, 70.23, -61.88, 12.33, -49.17],
        'couplings':[
                    [3.67, 15.22, 0.0, 0.0, 5.33, 10.16, 15.27],
                    [0.0, 0.0, 18.71, 0.0, 0.0, 0.0],
                    ],
        'interchain':25.65,
        'distances':[10.482, 3.394, 1.976, 6.944, 8.548, 8.134, 9.212, 9.262]
        }

# Easy manipulation
energies  = OmcZ['energies']   # meV
couplings = OmcZ['couplings']  # meV
interchain= OmcZ['interchain'] # meV
distances = OmcZ['distances']  # Angstroms

# Variables
gamma = float(sys.argv[-4]) # THz
e_rand = float(sys.argv[-3]) # meV
e_rand_rate = float(sys.argv[-2]) # THz
trial = int(sys.argv[-1])
size = 128
steps = 200000
step_size = 0.001 # picoseconds
# Initialization
Hamiltonian = mod_conduct.mk_periodic_Ham(
        size//len(energies)+1,
        mod_conduct.mk_unit_Ham(energies,couplings),
        interchain
        )
Hamiltonian = Hamiltonian[:size,:size]
assert Hamiltonian.shape == (size,size), 'Error in Hamiltonian creation.'
Ham = Hamiltonian.copy()
mask = mod_conduct.mk_mask(size)
rho0 = np.zeros((size,size),dtype=np.complex64)
rho0[size//2,size//2] = 1.0
np.random.seed(trial)

pop_t=np.zeros((steps+1,size+2),dtype=np.complex64)
pop_t[0]=np.array([0.0,*np.diagonal(rho0.real),0.0])

od1 = np.zeros((steps+1,size),dtype=np.complex64)
od1[0]=np.array([0.0, *np.diagonal(rho0,offset=1)])

od2 = np.zeros((steps+1,size-1),dtype=np.complex64)
od2[0]=np.array([0.0, *np.diagonal(rho0,offset=2)])

for i in tqdm(range(1,steps+1),desc='Propagating'):
    time_at = i * step_size
    if i == 1:
        rho, (pop, msd) = mod_conduct.propagate(Ham=Hamiltonian, rho=rho0, mask=mask, gamma=gamma, delta=step_size, distances=distances)
    if time_at%round(1/e_rand_rate,3)==0:
        Hamiltonian = mod_conduct.randomize_diagonal(Ham,e_rand)
        rho, (pop, msd) = mod_conduct.propagate(Ham=Hamiltonian, rho=rho, mask=mask, gamma=gamma, delta=step_size, distances=distances)
    else:
        rho, (pop, msd) = mod_conduct.propagate(Ham=Hamiltonian, rho=rho, mask=mask, gamma=gamma, delta=step_size, distances=distances)
    pop_t[i]=np.array([time_at,*np.diagonal(rho.real),msd])    
    od1[i]=np.array([time_at, *np.diagonal(rho,offset=1)])
    od2[i]=np.array([time_at, *np.diagonal(rho,offset=2)])

# np.savetxt(f'OmcZ_{gamma}_{e_rand}_{e_rand_rate}_{trial}.csv',pop_t,delimiter=',',fmt='%.8e')
np.save(f'short_{gamma}_{e_rand}_{e_rand_rate}_{trial}.npy',pop_t,allow_pickle=False)
np.save(f'short_{gamma}_{e_rand}_{e_rand_rate}_{trial}_1.npy',od1,allow_pickle=False)
np.save(f'short_{gamma}_{e_rand}_{e_rand_rate}_{trial}_2.npy',od2,allow_pickle=False)
