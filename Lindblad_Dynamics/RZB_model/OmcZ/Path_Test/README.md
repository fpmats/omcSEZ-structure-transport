# Path_Test

Lindblad propagation of the three OmcZ path variants without energetic disorder: both paths
(`long_on_short_on.py`), short path only (`long_off_short_on.py`; the coupling to site 4 is
switched off) and long path only (`long_on_short_off.py`; the 3-5 coupling is switched off).

The drivers take `gamma e_rand e_rand_rate trial`, e.g. `python long_on_short_on.py 100 0.0 0.005 0`.
The job scripts run each variant for gamma = 1-20 THz in steps of 1 (`job4.qsub`-`job6.qsub`) and
25-100 THz in steps of 5 (`job.qsub`-`job3.qsub`). Submit from this directory with the SGE
scheduler, e.g. `qsub job.qsub`.

Each run writes three trajectory files, `<variant>_<gamma>_0.0_0.005_0{,_1,_2}.npy`
(`<variant>` = `OmcZ`, `short` or `long`): populations and MSD, rho_{n,n+1}, and rho_{n,n+2}.
Because of their size (about 200 MB per file), the trajectory files are not included in this
repository. The data derived from them are provided:

* `save_paths.py` computes D from the MSD of each run and writes `{both,short,long}_path_raw.csv`
  (gamma, D in cm^2/s) and `{both,short,long}_path_filtered.csv` (gamma, mean, standard
  deviation and median of D). Used for main-text Fig. 5a.
* `omcz_coherences_100THz_0-10ps.csv`: rho_{3,4}, rho_{4,5} and rho_{3,5} in the cell where the
  electron starts (chain indices 66-68) for the three variants at gamma = 100 THz, 0-10 ps
  (every 1 fs), taken from the `_1` and `_2` trajectory files. Columns `<variant>_rho<ij>` hold the
  real parts and `<variant>_rho<ij>_imag` the imaginary parts. Used for main-text Fig. 5b.

`mod_conduct.py` holds the propagation routines used by the drivers.
