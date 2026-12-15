# Site energies and couplings

## `compute_parameters.py`

Recomputes every tight-binding parameter used in the propagation (18 site energies,
19 couplings) from the TURBOMOLE summary files in `run_summaries/`, and checks them against
the parameters used in the propagation (written in
`Lindblad_Dynamics/RZB_model/<protein>/single_run.py`). Site labels come from `../site_map.py`.

Usage: `python compute_parameters.py`
Output: `results/site_energies.csv`, `results/couplings.csv`, and a printed comparison;
all values agree with the propagation parameters to their rounding (largest difference 0.005 meV).

## Definitions

* **Site energy.** Single-heme model with the iron in the Fe(III) state (open-shell doublet).
  The site energy is the energy of the lowest unoccupied β orbital, i.e. the orbital that
  accepts the electron. Hemes that are copies of the same site are averaged: OmcE 301C/301D,
  OmcS 506A/506C and OmcZ 302B/302C. Energies are given relative to their mean over the
  repeat unit, converted with 1 Eh = 27211.4 meV.
* **Coupling.** Heme-pair model with both irons in the Fe(III) state. The coupling is the
  spin-flip-difference estimate
  V = ½ √[(ε₋ − ε₊)² − (ε↑ − ε↓)²].
  Here ε₊ and ε₋ are the two singly occupied orbitals of the high-spin (triplet) state, and
  ε↑ and ε↓ are the α and β orbitals of the open-shell singlet. The second term removes the
  energy misalignment of the two hemes from the triplet splitting.

The orbital energies are read from the `eigenvalue=` lines of each run's `summary.txt`,
in the order written by the job script:

| Run type | Lines |
|---|---|
| Single heme | 1 closed-shell HOMO; 2 and 3 open-shell singlet α/β; 4 Fe(III) β-HOMO; **5 Fe(III) β-LUMO** |
| Heme pair | 1 and 2 closed-shell HOMO/HOMO−1; 3 and 4 open-shell singlet; 5 and 6 Fe(II)/Fe(III) doublet; **7 and 8 triplet ε₊/ε₋**; **9 and 10 open-shell singlet ε↑/ε↓** |

## Data (`run_summaries/<protein>/{sites,pairs}/<heme or pair>/summary.txt`)

Each folder holds the job-level summary of the run that produced the published value
(total energies, ⟨S²⟩, orbital energies and the Mulliken composition of the frontier orbitals).
`runs.csv` lists, for every folder, the run (job) id and the run directory in `TurboMole/`,
which holds the full TURBOMOLE inputs and outputs.

**Run selection.** Some heme directories in `TurboMole/` contain more than one run. The runs used are:

* **OmcE 304D and OmcS 506A:** runs 8717523 and 8715703 (July 2024), computed on re-extracted structures.
* **OmcS hemes 503A and 504A:** these site energies, and the three couplings that involve them (502A+504A, 504A+503A, 503A+505A), come from the runs in `TurboMole/OmcS/5_avoid_vdW_contact/`. In those runs the structure was modified to remove a van der Waals contact between the two hemes.
