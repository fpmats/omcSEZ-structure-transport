# SI_geometry

## `plot_geometry_bars.py`

Bar graphs and LaTeX tables for every geometry feature computed by
`Post-processing_DFT/geometry_characterization/heme_geometry.py` (run it first, or let this
script call it). The overview figures are SI Figures 1-3.

Overview figures: two measurements per row (`OVERVIEW_ROWS`). In each panel the three proteins
sit side by side on one x axis (sites in wire order; interchain pairs shaded; primed site =
neighbouring protomer). Color = protein, as in main-text Fig. 5 (OmcE orange, OmcS green,
OmcZ blue); a desaturated shade = pre-opt, full color = post-opt:
    pre-opt               : crystal-structure coordinates (JSON `crystal`)
    post-opt              : constrained Fe(III) optimisations
                            (`TurboMole/<protein>/3_FeIII_site_energy_and_vibrations`)
    Fe(III) avoid-vdW     : (optional, `--include-avoid-vdw`) OmcS 503A/504A replaced by the
                            `TurboMole/OmcS/5_avoid_vdW_contact` geometries; identical elsewhere

Outputs (`./figures`, `./tables`):
  `figures/pairs/<feature>.{pdf,png}`      one figure per pair feature
  `figures/hemes/<feature>.{pdf,png}`      one figure per single-heme feature
  `figures/pair_features_overview.{pdf,png}`
  `figures/heme_features_overview_{bonds,structure}.{pdf,png}`
  `tables/pair_features_<geometry>.{tex,csv}`, `tables/heme_features_<geometry>.{tex,csv}`

Usage: `python plot_geometry_bars.py [--include-avoid-vdw] [--features Fe_Fe cnt_cnt ...]`
