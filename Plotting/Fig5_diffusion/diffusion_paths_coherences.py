import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from scipy.stats import describe, sem

mpl.rcParams["font.weight"] = "bold"
mpl.rcParams["axes.labelweight"] = "bold"
plt.rcParams['font.size'] =  30
plt.rcParams['axes.linewidth'] = 3

## 6.25THz randomization of 250meV
from pathlib import Path
REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
KEEP = REPO / "Lindblad_Dynamics" / "RZB_model" / "To_Keep" # D(gamma) CSVs
PATHS = REPO / "Lindblad_Dynamics" / "RZB_model" / "OmcZ" / "Path_Test" # OmcZ path variants

E_raw = np.loadtxt(KEEP / 'E_raw.csv',delimiter=',')
S_raw = np.loadtxt(KEEP / 'S_raw.csv',delimiter=',')
Z_raw = np.loadtxt(KEEP / 'Z_raw.csv',delimiter=',')

## No randomization
E_raw_no_rand = np.loadtxt(KEEP / 'E_raw_no_rand.csv',delimiter=',')
S_raw_no_rand = np.loadtxt(KEEP / 'S_raw_no_rand.csv',delimiter=',')
Z_raw_no_rand = np.loadtxt(KEEP / 'Z_raw_no_rand.csv',delimiter=',')

## Getting diffusion for difference paths of OmcZ without randomization
Z_b = np.loadtxt(PATHS / 'both_paths_raw.csv',delimiter=',')
Z_s = np.loadtxt(PATHS / 'short_path_raw.csv',delimiter=',')
Z_l = np.loadtxt(PATHS / 'long_path_raw.csv',delimiter=',')

## Getting the coherences for OmcZ
## File name is path_gamma_Erand_Erandrate_trial_offfromdiagonal.npy
# Commented out to use truncated CSVs extracted from .npy files
# off_1_b = np.load(PATHS / 'OmcZ_100.0_0.0_0.005_0_1.npy')
# off_1_s = np.load(PATHS / 'short_100.0_0.0_0.005_0_1.npy')
# off_1_l = np.load(PATHS / 'long_100.0_0.0_0.005_0_1.npy')
# off_2_b = np.load(PATHS / 'OmcZ_100.0_0.0_0.005_0_2.npy')
# off_2_s = np.load(PATHS / 'short_100.0_0.0_0.005_0_2.npy')
# off_2_l = np.load(PATHS / 'long_100.0_0.0_0.005_0_2.npy')
# x = off_1_b[:,0]
# r34_b=off_1_b[:,67]
# r45_b=off_1_b[:,68]
# r35_b=off_2_b[:,67]
# r34_s=off_1_s[:,67]
# r45_s=off_1_s[:,68]
# r35_s=off_2_s[:,67]
# r34_l=off_1_l[:,67]
# r45_l=off_1_l[:,68]
# r35_l=off_2_l[:,67]
coh = np.genfromtxt(PATHS / 'omcz_coherences_100THz_0-10ps.csv', delimiter=',', names=True)
x = coh['time_ps']
# Commented out to use complex coherences (Figure plots |rho|)
# r34_b, r45_b, r35_b = coh['both_rho34'],  coh['both_rho45'],  coh['both_rho35']
# r34_s, r45_s, r35_s = coh['short_rho34'], coh['short_rho45'], coh['short_rho35']
# r34_l, r45_l, r35_l = coh['long_rho34'],  coh['long_rho45'],  coh['long_rho35']
rho = lambda name: coh[name] + 1j*coh[name + '_imag']  # complex coherence
r34_b, r45_b, r35_b = rho('both_rho34'),  rho('both_rho45'),  rho('both_rho35')
r34_s, r45_s, r35_s = rho('short_rho34'), rho('short_rho45'), rho('short_rho35')
r34_l, r45_l, r35_l = rho('long_rho34'),  rho('long_rho45'),  rho('long_rho35')

def mk_array(loaded_csv):
    my_list = []
    for i in set(loaded_csv[:,0]):
        temp = loaded_csv[np.where(loaded_csv[:,0] == i)]
        my_list.append([describe(temp)[2][0],
                        describe(temp)[2][1],
                        np.sqrt(describe(temp)[3][1]),
                        sem(loaded_csv[np.where(loaded_csv[:,0] == i)],ddof=1)[1]
                       ])
    return np.array(my_list)

E = mk_array(E_raw)
S = mk_array(S_raw)
Z = mk_array(Z_raw)

# Plot settings
lw = 3
cs = 8
ms = 8
ls1, ls2, ls3 = 'solid','dashed','dotted'
fig, axs = plt.subplots(2,2, figsize=(25,20),layout='tight')

# Commented out to match the panel layout of the newest Figure
# (a OmcZ paths, b |rho_ij|, c without disorder, d with disorder)
# axs[0,0].plot(E_raw_no_rand[8:,0],E_raw_no_rand[8:,1]*1e4,color='#f27003',label='OmcE',marker='.',linewidth=lw,markersize=ms)
# axs[0,0].plot(S_raw_no_rand[8:,0],S_raw_no_rand[8:,1]*1e4,color='#009522',label='OmcS',marker='.',linewidth=lw,markersize=ms)
# axs[0,0].plot(Z_raw_no_rand[8:,0],Z_raw_no_rand[8:,1]*1e4,color='#0000d5',label='OmcZ',marker='.',linewidth=lw,markersize=ms)
# axs[0,0].set_ylabel(r'D (cm$^{2}$/s) $\cdot$ 10$^{-4}$')
# axs[0,0].set_xlabel('Dephasing Rate (THz)')
# # axs[0,0].legend(loc='upper left')
# axs[0,0].set_title('a)', fontweight='bold')
# axs[0,0].set_xlim(0,100)
# axs[0,0].set_ylim(0,)

# axs[0,1].errorbar(x=E[5:,0],y=E[5:,1]*1e4,yerr=E[5:,2]*1e4/2,color='#f27003',label='OmcE',capsize=8,linewidth=lw,markersize=ms,elinewidth=1)
# axs[0,1].errorbar(x=S[5:,0],y=S[5:,1]*1e4,yerr=S[5:,2]*1e4/2,color='#009522',label='OmcS',capsize=8,linewidth=lw,markersize=ms,elinewidth=1)
# axs[0,1].errorbar(x=Z[5:,0],y=Z[5:,1]*1e4,yerr=Z[5:,2]*1e4/2,color='#0000d5',label='OmcZ',capsize=8,linewidth=lw,markersize=ms,elinewidth=1)
# axs[0,1].set_ylabel(r'D (cm$^{2}$/s) $\cdot$ 10$^{-4}$')
# axs[0,1].set_xlabel('Dephasing Rate (THz)')
# axs[0,1].legend(loc='center',bbox_to_anchor=(1.25,0.5))
# axs[0,1].set_title('b)', fontweight='bold')
# axs[0,1].set_xlim(5,55)
# axs[0,1].set_ylim(0,)

# axs[1,0].plot(Z_b[:,0],Z_b[:,1]*1e4,color='#0000d5',label='Both Paths',marker='.',linewidth=lw,markersize=0,linestyle=ls1)
# axs[1,0].plot(Z_s[:,0],Z_s[:,1]*1e4,color='#0000d5',label='Short Path',marker='.',linewidth=lw,markersize=0,linestyle=ls2)
# axs[1,0].plot(Z_l[:,0],Z_l[:,1]*1e4,color='#0000d5',label='Long Path',marker='.',linewidth=lw,markersize=0,linestyle=ls3)
# axs[1,0].set_ylabel(r'D (cm$^{2}$/s) $\cdot$ 10$^{-4}$')
# axs[1,0].set_xlabel('Dephasing Rate (THz)')
# axs[1,0].legend(loc='lower right')
# axs[1,0].set_title('c)', fontweight='bold')
# axs[1,0].set_xlim(0,100)
# axs[1,0].set_ylim(0,)

# stop=10000 # Divide by 1000 to get number of picoseconds
# axs[1,1].plot(x[:stop],r34_b[:stop].real,c='blue',label=r'Both  $\rho_{3,4}$',lw=lw,linestyle=ls1)
# # axs[1,1].plot(x[:stop],r34_b[:stop].imag,c='blue',label=r'Both $\rho_{3,4}$',lw=lw,linestyle=ls1)
# axs[1,1].plot(x[:stop],r45_b[:stop].real,c='green',label=r'Both  $\rho_{4,5}$',lw=lw,linestyle=ls1)
# # axs[1,1].plot(x[:stop],r45_b[:stop].imag,c='green',label=r'Both $\rho_{4,5}$',lw=lw,linestyle=ls1)
# axs[1,1].plot(x[:stop],r35_b[:stop].real,c='cyan',label=r'Both  $\rho_{3,5}$',lw=lw,linestyle=ls1)
# # axs[1,1].plot(x[:stop],r35_b[:stop].imag,c='cyan',label=r'Both $\rho_{3,5}$',lw=lw,linestyle=ls1)
# axs[1,1].plot(x[:stop],r34_s[:stop].real,c='blue',label=r'Short $\rho_{3,4}$',lw=lw,linestyle=ls2)
# # axs[1,1].plot(x[:stop],r34_s[:stop].imag,c='blue',label=r'Short $\rho_{3,4}$',lw=lw,linestyle=ls2)
# axs[1,1].plot(x[:stop],r45_s[:stop].real,c='green',label=r'Short $\rho_{4,5}$',lw=lw,linestyle=ls2)
# # axs[1,1].plot(x[:stop],r45_s[:stop].imag,c='green',label=r'Short $\rho_{4,5}$',lw=lw,linestyle=ls2)
# axs[1,1].plot(x[:stop],r35_s[:stop].real,c='cyan',label=r'Short $\rho_{3,5}$',lw=lw,linestyle=ls2)
# # axs[1,1].plot(x[:stop],r35_s[:stop].imag,c='cyan',label=r'Short $\rho_{3,5}$',lw=lw,linestyle=ls2)
# axs[1,1].plot(x[:stop],r34_l[:stop].real,c='blue',label=r'Long  $\rho_{3,4}$',lw=lw,linestyle=ls3)
# # axs[1,1].plot(x[:stop],r34_l[:stop].imag,c='blue',label=r'Long $\rho_{3,4}$',lw=lw,linestyle=ls3)
# axs[1,1].plot(x[:stop],r45_l[:stop].real,c='green',label=r'Long  $\rho_{4,5}$',lw=lw,linestyle=ls3)
# # axs[1,1].plot(x[:stop],r45_l[:stop].imag,c='green',label=r'Long $\rho_{4,5}$',lw=lw,linestyle=ls3)
# axs[1,1].plot(x[:stop],r35_l[:stop].real,c='cyan',label=r'Long  $\rho_{3,5}$',lw=lw,linestyle=ls3)
# # axs[1,1].plot(x[:stop],r35_l[:stop].imag,c='cyan',label=r'Long $\rho_{3,5}$',lw=lw,linestyle=ls3)
# axs[1,1].ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
# axs[1,1].set_ylabel(r'Re($\rho_{i,j}$)',fontsize=30,fontweight='bold')
# # axs[1,1].set_ylabel(r'Im($\rho_{i,j}$)',fontsize=30,fontweight='bold')
# axs[1,1].set_xlabel(r'Time (ps)',fontsize=30,fontweight='bold')
# axs[1,1].set_title('d)',fontweight='bold')
# axs[1,1].set_xlim(0,10)
# # axs[1,1].legend(loc='upper right',fontsize=12)
# axs[1,1].legend(loc='center',bbox_to_anchor=(1.25,0.5))

# ## h, l = axs[1,1].get_legend_handles_labels()

axs[1,0].plot(E_raw_no_rand[8:,0],E_raw_no_rand[8:,1]*1e4,color='#f27003',label='OmcE',marker='.',linewidth=lw,markersize=ms)
axs[1,0].plot(S_raw_no_rand[8:,0],S_raw_no_rand[8:,1]*1e4,color='#009522',label='OmcS',marker='.',linewidth=lw,markersize=ms)
axs[1,0].plot(Z_raw_no_rand[8:,0],Z_raw_no_rand[8:,1]*1e4,color='#0000d5',label='OmcZ',marker='.',linewidth=lw,markersize=ms)
axs[1,0].set_ylabel(r'D (cm$^{2}$/s) $\cdot$ 10$^{-4}$')
axs[1,0].set_xlabel('Dephasing Rate (THz)')
# axs[1,0].legend(loc='upper left')
axs[1,0].set_title('c)', fontweight='bold')
axs[1,0].set_xlim(0,100)
axs[1,0].set_ylim(0,)

axs[1,1].errorbar(x=E[5:,0],y=E[5:,1]*1e4,yerr=E[5:,2]*1e4/2,color='#f27003',label='OmcE',capsize=8,linewidth=lw,markersize=ms,elinewidth=1)
axs[1,1].errorbar(x=S[5:,0],y=S[5:,1]*1e4,yerr=S[5:,2]*1e4/2,color='#009522',label='OmcS',capsize=8,linewidth=lw,markersize=ms,elinewidth=1)
axs[1,1].errorbar(x=Z[5:,0],y=Z[5:,1]*1e4,yerr=Z[5:,2]*1e4/2,color='#0000d5',label='OmcZ',capsize=8,linewidth=lw,markersize=ms,elinewidth=1)
axs[1,1].set_ylabel(r'D (cm$^{2}$/s) $\cdot$ 10$^{-4}$')
axs[1,1].set_xlabel('Dephasing Rate (THz)')
axs[1,1].legend(loc='center',bbox_to_anchor=(1.25,0.5))
axs[1,1].set_title('d)', fontweight='bold')
axs[1,1].set_xlim(5,55)
axs[1,1].set_ylim(0,)

axs[0,0].plot(Z_b[:,0],Z_b[:,1]*1e4,color='#0000d5',label='Both Paths',marker='.',linewidth=lw,markersize=0,linestyle=ls1)
axs[0,0].plot(Z_s[:,0],Z_s[:,1]*1e4,color='#0000d5',label='Short Path',marker='.',linewidth=lw,markersize=0,linestyle=ls2)
axs[0,0].plot(Z_l[:,0],Z_l[:,1]*1e4,color='#0000d5',label='Long Path',marker='.',linewidth=lw,markersize=0,linestyle=ls3)
axs[0,0].set_ylabel(r'D (cm$^{2}$/s) $\cdot$ 10$^{-4}$')
axs[0,0].set_xlabel('Dephasing Rate (THz)')
axs[0,0].legend(loc='lower right')
axs[0,0].set_title('a)', fontweight='bold')
axs[0,0].set_xlim(0,100)
axs[0,0].set_ylim(0,)

stop=10000 # Divide by 1000 to get number of picoseconds
prefactor=1e3
axs[0,1].plot(x[:stop],np.absolute(r34_b[:stop])*prefactor,c='blue',label=r'Both  $\rho_{3,4}$',lw=lw,linestyle=ls1)
axs[0,1].plot(x[:stop],np.absolute(r45_b[:stop])*prefactor,c='green',label=r'Both  $\rho_{4,5}$',lw=lw,linestyle=ls1)
axs[0,1].plot(x[:stop],np.absolute(r35_b[:stop])*prefactor,c='cyan',label=r'Both  $\rho_{3,5}$',lw=lw,linestyle=ls1)
axs[0,1].plot(x[:stop],np.absolute(r34_s[:stop])*prefactor,c='blue',label=r'Short $\rho_{3,4}$',lw=lw,linestyle=ls2)
axs[0,1].plot(x[:stop],np.absolute(r45_s[:stop])*prefactor,c='green',label=r'Short $\rho_{4,5}$',lw=lw,linestyle=ls2)
axs[0,1].plot(x[:stop],np.absolute(r35_s[:stop])*prefactor,c='cyan',label=r'Short $\rho_{3,5}$',lw=lw,linestyle=ls2)
axs[0,1].plot(x[:stop],np.absolute(r34_l[:stop])*prefactor,c='blue',label=r'Long  $\rho_{3,4}$',lw=lw,linestyle=ls3)
axs[0,1].plot(x[:stop],np.absolute(r45_l[:stop])*prefactor,c='green',label=r'Long  $\rho_{4,5}$',lw=lw,linestyle=ls3)
axs[0,1].plot(x[:stop],np.absolute(r35_l[:stop])*prefactor,c='cyan',label=r'Long  $\rho_{3,5}$',lw=lw,linestyle=ls3)
axs[0,1].ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
axs[0,1].set_ylabel(r'|$\rho_{i,j}$| $\cdot \ 10^{-3}$ ',fontsize=30,fontweight='bold')
axs[0,1].set_xlabel(r'Time (ps)',fontsize=30,fontweight='bold')
axs[0,1].set_title('b)',fontweight='bold')
axs[0,1].set_xlim(0,10)
# axs[0,1].legend(loc='upper right',fontsize=12)
axs[0,1].legend(loc='center',bbox_to_anchor=(1.25,0.5))
## h, l = axs[0,1].get_legend_handles_labels()


fig.savefig('Diffusion_Randomization_Paths_Coherences_20251009.png',dpi=600,transparent=True)
fig.savefig('Diffusion_Randomization_Paths_Coherences_20251009.pdf',dpi=600,transparent=True)

