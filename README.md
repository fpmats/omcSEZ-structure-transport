# omcSEZ-structure-transport

Data and code for "Structural Diversity and Electron Transport in the Multiheme Cytochromes OmcS, OmcE, and OmcZ".
Most directories have their own `README.md` with details.

## Directories

* `PDBs/`: the cryo-EM structures used for OmcS (6EF8), OmcE (7TFS) and OmcZ (7LQ5), and the Fortran program
  (`extract_res_from_pdb/`) that extracts the heme models from them.
* `TurboMole/`: TURBOMOLE 7.7.1 inputs and text outputs for each protein, in the order of the workflow:
  Fe(II) and Fe(III) geometry optimizations, single-heme site energies and vibrations, heme-pair couplings,
  and (OmcS only) the re-optimization that removes a van der Waals contact.
* `Post-processing_DFT/`: analysis of the DFT results: nuclear-geometry JSON files and the scripts that build
  them, heme and heme-pair geometry descriptors, site energies and couplings, and IR/Raman spectra.
  `site_map.py` maps the site numbering of the paper to the PDB heme names.
* `Lindblad_Dynamics/`: the Lindblad propagation code and SGE job scripts for each protein and for the OmcZ path
  variants, and the resulting diffusion coefficients as a function of dephasing rate.
* `Plotting/`: scripts that make the main-text and SI figures from the data above.

## Environment

```
conda env create -f environment.yml
conda activate omcSEZ-structure-transport
```

TURBOMOLE (we used v7.7.1) is needed only to re-run the DFT calculations. The full propagation trajectories are not included
because of their size; they can be regenerated with the code in `Lindblad_Dynamics/`.
