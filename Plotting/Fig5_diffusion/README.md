# Fig5_diffusion

## `diffusion_paths_coherences.py`

Main-text Figure 5:
  a) OmcZ path variants (both, short, long path) without energetic disorder, D vs dephasing rate:
     `Lindblad_Dynamics/RZB_model/OmcZ/Path_Test/{both,short,long}_path_raw.csv`
  b) magnitude of the OmcZ coherences |rho_{3,4}|, |rho_{4,5}| and |rho_{3,5}| at gamma = 100 THz
     over the first 10 ps: `Path_Test/omcz_coherences_100THz_0-10ps.csv`
  c) D vs dephasing rate without energetic disorder: `Lindblad_Dynamics/RZB_model/To_Keep/{E,S,Z}_raw_no_rand.csv`
  d) D vs dephasing rate with energetic disorder (mean and spread over trials): `To_Keep/{E,S,Z}_raw.csv`

The full trajectories behind these files are not included in this repository because of their
size; they can be regenerated with the scripts in `Lindblad_Dynamics/RZB_model/` (see the README
files there).

Usage: `python diffusion_paths_coherences.py`
Output: `Diffusion_Randomization_Paths_Coherences_20251009.{pdf,png}`
