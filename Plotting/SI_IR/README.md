# SI_IR

All three scripts read the CSV files in `Post-processing_DFT/vibrational_analysis/data/`
(written by `extract_vibrational_data.py`) and write to `./figures`.

## `plot_ir_annotated.py`

Annotated IR spectrum of one heme (SI Figure 4; OmcE site 2 = PDB heme 303D).

Broken wavenumber axis (0-1800 | 2800-3800 cm^-1), red curve is the broadened spectrum normalised to its
maximum, black normal-mode sticks normalised to the strongest mode, peaks numbered 1.-16.,
with curly braces for the grouped peaks 6 and 12. Peak labels are placed at the maximum of
the curve/sticks inside each search window, so they follow the data.

Data: `<prot>_<heme>_{spectra,modes}.csv`
Usage: `python plot_ir_annotated.py [--protein OmcE --heme 303D]`
Output: `figures/IR_annotated_<prot>_<heme>.{pdf,png}`

## `plot_ir_combined.py`

Combined IR figure of all hemes (SI Figure 5).

Layout:
  - a) OmcS on the top left, b) OmcE on the bottom left, c) OmcZ on the right;
  - each panel stacks one heme per site with an offset of 1, in wire order, including the
    periodic copy from the neighbouring chain (primed site);
  - broken wavenumber axis (0-1900 | 2800-3800 cm^-1);
  - broadened spectrum normalised to its maximum, black normal-mode sticks normalised to the
    strongest mode.
Colours follow main-text Fig. 5: OmcE orange, OmcS green, OmcZ blue. Each heme has the same
height in every panel, and the OmcZ panel is bottom-aligned with OmcE.

Data: `<prot>_<heme>_{spectra,modes}.csv`
Usage: `python plot_ir_combined.py`
Output: `figures/IR_combined.{pdf,png}`

## `plot_vibrational_spectra.py`

IR and Raman spectra for every single-heme Fe(III) model: broken wavenumber axis
(0-1900 | 2800-3800 cm^-1), broadened spectrum normalised to its maximum, normal-mode sticks
(normalised to the strongest mode) drawn underneath, and for the per-protein figures the hemes
stacked with an offset of 1.

Outputs (`./figures`):
  `<prot>_<heme>_IR_Raman.{pdf,png}`   one figure per heme, IR (top) and Raman (bottom)
  `<prot>_IR_stack.{pdf,png}`          all hemes of one protein, stacked (wire order)
  `<prot>_Raman_stack.{pdf,png}`

Usage: `python plot_vibrational_spectra.py [--include-alt] [--xbreak 1900 2800]`
