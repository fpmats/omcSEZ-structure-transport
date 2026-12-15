# Fig6_models

## `all_corrected.py`

2-, 3- and 4-level models for main-text Fig. 6b.

For every model the mean-squared displacement (MSD) is computed from the rate equations
(2-level, 3-level, 4-level open chain, and 4-level ring 0-1-2-3-0 whose closing bond is the
OmcE interchain coupling) and from the exact Lindblad solution. All models start on the same
site (site 0 = OmcE heme 1) and use the same geometry. The rate-equation curves use the
general residue (Laplace) solution given in the SI.

Every analytic curve is checked against an independent numerical solution at run time
(rate equations: matrix exponential; Lindblad: direct propagation), and the script stops
if any check fails. The 4-level open-chain curve is also checked against the modal formula
in `nowshin_all.py`.

Usage: `python all_corrected.py`
Output: `MSD_models_corrected.csv`

## `figure6_code_corrected.py`

Main-text Fig. 6: panel a (D vs dephasing rate) from `sheet1.xlsx`, panel b (normalised MSD)
from `MSD_models_corrected.csv`.

Usage: `python figure6_code_corrected.py`
Output: `final_combined_panel_a_b_corrected.{pdf,png}`
