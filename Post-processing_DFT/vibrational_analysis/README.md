# vibrational_analysis

## `extract_vibrational_data.py`

Extract IR and Raman data for every single-heme Fe(III) TURBOMOLE 7.7.1 calculation
and write tidy CSV files used by `plot_vibrational_spectra.py`.

Broadened spectra: the `vibspec.dat` / `ramspec.dat` files in each run directory were made
with TURBOMOLE `mkspec` (Gaussian, rms linewidth 10 cm^-1, scale 1.0, relative intensity,
Raman = (unpol,unpol)). The same settings are reproduced here.

What is produced (all inside `./data`, nothing is written outside this directory):
  `data/<prot>_<heme>_modes.csv`    one row per normal mode (frequency, IR km/mol,
                                    Raman (unpol,unpol) stick, Raman T,T / II,II cross sections,
                                    polarizability-derivative invariants a', gamma')
  `data/<prot>_<heme>_spectra.csv`  broadened IR and Raman on a 0.5 cm^-1 grid
  `data/summary.csv`                imaginary modes + validation against the original
                                    `vibspec.dat` / `ramspec.dat` in the run directory

IR broadening is done in numpy (Gaussian, sigma = 10 cm^-1) and reproduces `mkspec`'s
`vibspec.dat` to <1e-4. Raman is computed by running `mkspec` itself on a COPY of
control+vibspectrum in a temporary directory, because `mkspec`'s (unpol,unpol) weighting is
not simply T,T+II,II from $raman spectrum. Raman stick heights are read from a `mkspec` run
with a 0.02 cm^-1 linewidth, so sticks and broadened curve are mutually consistent

Requires TURBOMOLE 7.7.1 on PATH (on our HPC that is: `module use <module_path>;
module load turbomole/7.7.1`). See `../run_all.sh`.

Usage:  `python extract_vibrational_data.py [--include-alt] [--nproc 16]`

## `heme_runs.py`

Registry of the TURBOMOLE 7.7.1 vibrational (aoforce/egrad/intense) run directories
used for the SI IR/Raman spectra of every single-heme Fe(III) model.

Heme order (`ORDER`) is the main-text site order from `../site_map.py`
(`../nuclear_geometry/*_NG.json`), i.e. the
order of the hemes along the wire, with the interchain heme first.

## `mode_composition.py`

Atom-group composition of the IR peaks labelled in the annotated spectrum
(`plot_ir_annotated.py`; OmcE site 2 = heme 303D).

For each normal mode k, the mass-weighted squared Cartesian displacement of every atom,
m_i |u_ik|^2 (u from TURBOMOLE's `vib_normal_modes`), is normalised over the molecule. That
gives the fraction of the mode's kinetic energy on each atom. Atoms are summed into chemical
groups (Fe, pyrrole N, C_alpha, C_beta, meso C/H, methyl, thioether, propionate stub, His ring,
His C-H, His N-H, His/Cys stubs). Each labelled window is then averaged over its modes,
weighted by IR intensity. This is a composition analysis, not a full potential-energy
distribution (PED): it says which atoms move, not which internal coordinate.

Reads (read-only): the 303D run directory listed in `heme_runs.RUNS` (`vib_normal_modes`, `coord`)
and `data/OmcE_303D_modes.csv`. Usage: `python mode_composition.py`
