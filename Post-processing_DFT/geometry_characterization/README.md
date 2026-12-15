# geometry_characterization

## `heme_geometry.py`

Per-heme and heme-pair geometry descriptors for every nuclear-geometry (NG) JSON file in
`../nuclear_geometry/`.

Descriptors: Fe-ligand and macrocycle bond lengths, out-of-plane distortions (q, q0, doming,
ruffling, saddling), C-S-C and His angles, and, for neighbouring heme pairs, Fe-Fe distance,
interplanar and relative-orientation angles and the shortest inter-heme contacts.
Heme pairs are read from the JSON (`pair_names` and `interchain_names`). Pair angles are also
given in a sign-independent form (`*_folded`, mapped to 0-90 deg), because the heme normal and
charge-carrier vectors have an arbitrary sign (e.g. 166.5 deg and 13.5 deg describe the same
interplanar angle).

Coordinates in the JSON are in bohr. The per-protein `results/<geometry>/<protein>_<geometry>.out`
files are in bohr; the tables (`results/<geometry>/*_angstrom_degrees.csv`) are in Angstrom/degrees.

Usage:
  `python heme_geometry.py`                     all JSONs, Fe(III) optimised geometries
                                                (`TurboMole/<protein>/3_FeIII_site_energy_and_vibrations`)
  `python heme_geometry.py --geometry crystal`  crystal-structure coordinates
  `python heme_geometry.py --avoid-vdw`         OmcS 503A/504A from `fe3_avoid_vdw`
                                                (`TurboMole/OmcS/5_avoid_vdW_contact`)
