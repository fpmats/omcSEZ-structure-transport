# Add_Coords

Builds the nuclear-geometry (NG) JSON files `new_<protein>_NG.json` from the deposited PDB files
and the TURBOMOLE runs. The results are identical to `../nuclear_geometry/*_NG.json`.

Run order:
1. Build the residue-extraction program: `cd ../../PDBs/extract_res_from_pdb && make`
2. `python append_IDs_to_json.py`
3. `python createNG_JSON.py`

## `append_IDs_to_json.py`

Extracts every heme model from the PDB files in `PDBs/structures/` with the `res_extract`
program (`PDBs/extract_res_from_pdb/`, by Dr. Luke Nambi Mohanam), using the `res_extract`
options defined in the script. For each heme it writes the crystal-structure coordinates to
`./<protein>_<heme>/{control,coord}` and appends the PDB atom IDs to `new_<protein>_NG.json`.
Functions to validate the resulting dictionary are included for when a new heme is added.

## `createNG_JSON.py`

Adds the coordinates of each heme to `new_<protein>_NG.json`, read from the `coord` file named
in the `control` file of each run directory: the crystal structure (`./<protein>_<heme>/`, from
`append_IDs_to_json.py`), the Fe(III) optimisation
(`TurboMole/<protein>/3_FeIII_site_energy_and_vibrations/`) and, for OmcS 503A/504A, the
avoid-vdW optimisation (`TurboMole/OmcS/5_avoid_vdW_contact/`).
