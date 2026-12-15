# 6_plotting

## `site_energies_and_couplings.py`

Site energies and couplings of main-text Figure 4: one 12 x 6 in panel per protein, with the
site energies relative to the lowest site and the couplings (meV) written on the arrows.
  a) OmcS: `OmcS_energies_couplings.png`
  b) OmcE: `OmcE_energies_couplings.png`
  c) OmcZ: `OmcZ_energies_couplings.png` (the dotted level and arrows mark site 4, which sits on
     the long path 3-4-5; the short path couples site 3 directly to site 5)

The values are those used in the propagation (`Lindblad_Dynamics/RZB_model/<protein>/single_run.py`;
see `Post-processing_DFT/site_energies_and_couplings/`).

The three panels were arranged into Figure 4 by hand (a and b on top, c centred below).

Usage: `python site_energies_and_couplings.py`
