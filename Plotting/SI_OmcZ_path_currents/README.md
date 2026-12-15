# SI_OmcZ_path_currents

**Data availability.** SI Figure 6 is computed from the full 0-200 ps trajectories of the three OmcZ
path variants (both paths, short path only, long path only) at the dephasing rates shown. Because of
their size (about 200 MB per file, several GB in total), these trajectory files are not included in
this repository. The windowed current ratios used in panels a-b are provided in
`omcz_path_currents_180-200ps.csv` and `omcz_path_currents_180-200ps_popweighted.csv`, and the
trajectories can be regenerated with the scripts in `Lindblad_Dynamics/RZB_model/OmcZ/Path_Test/`
(`long_on_short_on.py`, `long_on_short_off.py`, `long_off_short_on.py`; arguments as in the job scripts there).

## `omcz_path_currents.py`

Path-resolved currents and site-4 population for the OmcZ path variants.

Reads the OmcZ path-test trajectories:
  `Lindblad_Dynamics/RZB_model/OmcZ/Path_Test/{OmcZ,short,long}_<gamma>_0.0_0.005_0{,_1,_2}.npy`
  (populations + MSD; rho_{n,n+1}; rho_{n,n+2}), no disorder, 128-site open chain,
  start at index 64 = site 1 of cell 8 (site s of cell c sits at index 8c + s - 1).

Current from site a to site b (Lindblad equation, pure dephasing; SI Appendix B.2):
      J_{a->b}(t) = (2 V_ab / hbar) Im rho_ab(t)        [ps^-1]
For every cell, the bond currents are normalised by the current entering site 3 through
bond 2-3, J_23, which removes the sign (left/right of the start site) and the overall decay.
Currents through a bond whose coupling is switched off in a variant are zero by definition.
Conservation on site 3: dp_3/dt = J_23 - J_34 - J_35.
The packet is still spreading, so J_34 and J_45 differ by the rate at which site 4 fills or
drains (dp_4/dt = J_34 - J_45); J_45 is the current the long branch delivers to site 5.
Cell weights w (criterion): `pop` = population on sites 2-5 of the cell (default, no threshold);
`5pct` = 1 if |J_23| exceeds 5% of the largest |J_23| at that time, else 0.
Panel a: sum(w*J_b*sign(J_23)) / sum(w*|J_23|) over 180-200 ps (every 0.1 ps), cells 7-8 excluded.
Panels c-h: weighted mean over cells of J_b*sign(J_23) over the whole run (0-200 ps).

Usage: `python omcz_path_currents.py [--recompute] [--with-center]`
Outputs: `omcz_path_currents[_5pct][_with_center].{pdf,png}`; `_with_center` keeps cells 7-8 in panels c-h.
