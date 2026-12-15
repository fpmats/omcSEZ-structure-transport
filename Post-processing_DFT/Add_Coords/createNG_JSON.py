# Section I: Imports
from pathlib import Path
import subprocess
import json

# Section II: Variable Definitions
## A lot of absolute paths are being referenced here. 
from pathlib import Path
REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root

OmcE_path = str(REPO / 'Post-processing_DFT/Add_Coords/new_OmcE_NG.json')
OmcE_user_args = {'title':'OmcE_7tfs',
                  'site_orders':[[304,303,302,301]],
                  'number_of_sites':4,
                  'site_names':['301C','304D','303D','302D','301D'],
                  'pair_names':['304D+303D','303D+302D','302D+301D'],
                  'interchain_names':['301C+304D']
                 }
OmcE_heme_args = {'301C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcE/3_FeIII_site_energy_and_vibrations/301C/TURBOMOLE-8202607-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
             'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcE_301C')},
             '301D':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcE/3_FeIII_site_energy_and_vibrations/301D/TURBOMOLE-8205494-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
             'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcE_301D')},
             '302D':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcE/3_FeIII_site_energy_and_vibrations/302D/TURBOMOLE-8205605-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
             'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcE_302D')},
             '303D':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcE/3_FeIII_site_energy_and_vibrations/303D/TURBOMOLE-8205621-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
             'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcE_303D')},
             '304D':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcE/3_FeIII_site_energy_and_vibrations/304D/TURBOMOLE-8717523-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
             'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcE_304D')},
            }
OmcS_path = str(REPO / 'Post-processing_DFT/Add_Coords/new_OmcS_NG.json')
OmcS_user_args = {'title':'OmcS_6ef8',
                  'site_orders':[[506,501,502,504,503,505]],
                  'number_of_sites':6,
                  'site_names':['506A','501A','502A','504A','503A','505A','506C'],
                  'pair_names':['506A+501A','501A+502A','502A+504A','504A+503A','503A+505A'],
                  'interchain_names':['505A+506C']
                 }
OmcS_heme_args = {'506A':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/506A/TURBOMOLE-8715703-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_506A')},
              '502A':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/502A/TURBOMOLE-8205780-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_502A')},
              '503A':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/503A/TURBOMOLE-8205833-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':str(REPO / 'TurboMole/OmcS/5_avoid_vdW_contact/503A/TURBOMOLE-7917269-1/oxidized'),
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_503A')},
              '504A':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/504A/TURBOMOLE-8205890-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':str(REPO / 'TurboMole/OmcS/5_avoid_vdW_contact/504A/TURBOMOLE-7917261-1/oxidized'),
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_504A')},
              '506C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/506C/TURBOMOLE-8205958-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_506C')},
              '505A':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/505A/TURBOMOLE-8205917-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_505A')},
              '501A':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcS/3_FeIII_site_energy_and_vibrations/501A/TURBOMOLE-8205739-1/oxidized'),
              'fe2_minimum_energy':'',
              'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcS_501A')},
             }
OmcZ_path = str(REPO / 'Post-processing_DFT/Add_Coords/new_OmcZ_NG.json')
OmcZ_user_args = {'title':'OmcZ_7lq5',
                  'site_orders':[[308,305,307,306,304,301,303,302],[308,305,307,304,301,303,302]],
                  'number_of_sites':8,
                  'site_names':['302C','303C','301C','304C','306C','307C','305C','308C','302B'],
                  'pair_names':['305C+308C','307C+305C','306C+307C','307C+304C','304C+306C','301C+304C','303C+301C','302C+303C'],
                  'interchain_names':['308C+302B']
                 }
OmcZ_heme_args = {'307C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/307C/TURBOMOLE-8221213-1/oxidized'),
             'fe2_minimum_energy':'',
              'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_307C')},
             '301C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/301C/TURBOMOLE-8220777-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_301C')},
             '302B':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/302B/TURBOMOLE-8220953-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_302B')},
             '302C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/302C/TURBOMOLE-8220918-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_302C')},
             '303C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/303C/TURBOMOLE-8221091-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_303C')},
             '308C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/308C/TURBOMOLE-8221238-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_308C')},
             '304C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/304C/TURBOMOLE-8221110-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_304C')},
             '305C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/305C/TURBOMOLE-8221142-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_305C')},
             '306C':
             {'fe3_minimum_energy':str(REPO / 'TurboMole/OmcZ/3_FeIII_site_energy_and_vibrations/306C/TURBOMOLE-8221153-1/oxidized'),
             'fe2_minimum_energy':'',
             'fe3_avoid_vdw':'',
              'crystal':str(REPO / 'Post-processing_DFT/Add_Coords/OmcZ_306C')},
            }


# Section III: Functions
def mk_dict(heme_spec: str,
            control_dir: str,
            geom_class: str) -> dict:
    """
    Build a nested dictionary ready to be merged into a master JSON file.

    Parameters
    ----------
    heme_spec : str
        Index + chain label (e.g. "301C").
    control_dir : str
        Absolute path to the directory that contains the Turbomole `control` file.
    geom_class : str
        Geometry class (e.g. "fe3_minimum_energy").

    Returns
    -------
    dict
        {
          geom_class: {
              "nuclear_geometry": {
                  heme_spec: { "values": [...], "key": <path> }
              }
          }
        }
    """
    if not control_dir.strip():  # Skip if empty or only whitespace
        print(f"Skipping {heme_spec} {geom_class}: control_dir not given.")
        return None
    
    control_dir = Path(control_dir)
    control_file = control_dir / "control"
    
    if not control_file.is_file():
        raise FileNotFoundError(f"`control` file not found in {control_dir}")

    # ---- Find the coord file referenced in `control`
    try:
        res = subprocess.run(
            ["grep", "-m", "1", "$coord", str(control_file)],
            check=True, capture_output=True, text=True
        )
    except subprocess.CalledProcessError as e:
        raise RuntimeError("Could not locate $coord line in control file") from e

    coord_relative = next(
        (tok[5:] for tok in res.stdout.split() if tok.startswith("file=")),
        None
    )
    if coord_relative is None:
        raise ValueError("No `file=` token found after $coord in control file")

    coord_path = control_dir / coord_relative

    # ---- Parse the coord file
    added = []
    with coord_path.open() as fh:
        # skip to the first "$coord" line
        for line in fh:
            if line.strip().startswith("$coord"):
                break
        for line in fh:
            line = line.strip()
            if line.startswith("$"):      # reached the next section
                break
            parts = line.split()
            if len(parts) not in (4, 5):
                raise ValueError(f"Unrecognised coord line: {line}")

            x, y, z, elem, *rest = parts
            added.append({
                "coord": {"x": float(x), "y": float(y), "z": float(z)},
                "element": elem,
                "frozen": bool(rest and rest[0] == "f")
            })

    # ---- Build the object
    path_key = f"/{geom_class}/nuclear_geometry/{heme_spec}/values"
    return {geom_class: {
        "nuclear_geometry": {
            heme_spec: {
                "values": added,
                "key": path_key
            }
        }
    }
           }

def _deep_update(target: dict, incoming: dict) -> None:
    """Recursively merge *incoming* into *target* (in-place)."""
    for k, v in incoming.items():
        if k in target and isinstance(target[k], dict) and isinstance(v, dict):
            _deep_update(target[k], v)
        else:
            target[k] = v

def append_to_json_dict(new_data: dict, filename="data.json") -> None:
    """Append/merge *new_data* into a JSON dictionary stored in *filename*."""
    path = Path(filename)
    if path.exists():
        try:
            with path.open() as f:
                file_data = json.load(f)
            if not isinstance(file_data, dict):
                raise ValueError("Root JSON object is not a dictionary")
        except (json.JSONDecodeError, ValueError):
            file_data = {}
    else:
        file_data = {}

    _deep_update(file_data, new_data)

    with path.open("w") as f:
        json.dump(file_data, f, indent=4)

# Section IV: Usage
append_to_json_dict(OmcE_user_args,OmcE_path)
for key in OmcE_heme_args:
    if (data := mk_dict(key,OmcE_heme_args[key]['fe3_minimum_energy'],'fe3_minimum_energy')): append_to_json_dict(data,OmcE_path)
    if (data := mk_dict(key,OmcE_heme_args[key]['fe2_minimum_energy'],'fe2_minimum_energy')): append_to_json_dict(data,OmcE_path)
    if (data := mk_dict(key,OmcE_heme_args[key]['fe3_avoid_vdw'],'fe3_avoid_vdw')): append_to_json_dict(data,OmcE_path)
    if (data := mk_dict(key,OmcE_heme_args[key]['crystal'],'crystal')): append_to_json_dict(data,OmcE_path)

append_to_json_dict(OmcS_user_args,OmcS_path)
for key in OmcS_heme_args:
    if (data := mk_dict(key,OmcS_heme_args[key]['fe3_minimum_energy'],'fe3_minimum_energy')): append_to_json_dict(data,OmcS_path)
    if (data := mk_dict(key,OmcS_heme_args[key]['fe2_minimum_energy'],'fe2_minimum_energy')): append_to_json_dict(data,OmcS_path)
    if (data := mk_dict(key,OmcS_heme_args[key]['fe3_avoid_vdw'],'fe3_avoid_vdw')): append_to_json_dict(data,OmcS_path)
    if (data := mk_dict(key,OmcS_heme_args[key]['crystal'],'crystal')): append_to_json_dict(data,OmcS_path)

append_to_json_dict(OmcZ_user_args,OmcZ_path)
for key in OmcZ_heme_args:
    if (data := mk_dict(key,OmcZ_heme_args[key]['fe3_minimum_energy'],'fe3_minimum_energy')): append_to_json_dict(data,OmcZ_path)
    if (data := mk_dict(key,OmcZ_heme_args[key]['fe2_minimum_energy'],'fe2_minimum_energy')): append_to_json_dict(data,OmcZ_path)
    if (data := mk_dict(key,OmcZ_heme_args[key]['fe3_avoid_vdw'],'fe3_avoid_vdw')): append_to_json_dict(data,OmcZ_path)
    if (data := mk_dict(key,OmcZ_heme_args[key]['crystal'],'crystal')): append_to_json_dict(data,OmcZ_path)

