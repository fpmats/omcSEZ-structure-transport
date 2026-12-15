from pathlib import Path

REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
BACKUP = REPO / "TurboMole"

_E = BACKUP / "OmcE/3_FeIII_site_energy_and_vibrations"
_S = BACKUP / "OmcS/3_FeIII_site_energy_and_vibrations"
_SV = BACKUP / "OmcS/5_avoid_vdW_contact"
_Z = BACKUP / "OmcZ/3_FeIII_site_energy_and_vibrations"

# (protein, heme) -> run directory containing vibspectrum + control($raman spectrum)
RUNS = {
    # OmcE (PDB 7TFS)
    ("OmcE", "301C"): _E / "301C/TURBOMOLE-8202607-1/oxidized/TURBOMOLE-8728759-1",
    ("OmcE", "301D"): _E / "301D/TURBOMOLE-8205494-1/oxidized/TURBOMOLE-8794089-1",
    ("OmcE", "302D"): _E / "302D/TURBOMOLE-8205605-1/oxidized/TURBOMOLE-8794092-1",
    ("OmcE", "303D"): _E / "303D/TURBOMOLE-8205621-1/oxidized/TURBOMOLE-8794093-1",
    ("OmcE", "304D"): _E / "304D/TURBOMOLE-8717523-1/oxidized/TURBOMOLE-8794129-1",
    # OmcS (PDB 6EF8)
    ("OmcS", "501A"): _S / "501A/TURBOMOLE-8205739-1/oxidized/TURBOMOLE-9032116-1",
    ("OmcS", "502A"): _S / "502A/TURBOMOLE-8205780-1/oxidized/TURBOMOLE-9032120-1",
    ("OmcS", "503A"): _S / "503A/TURBOMOLE-8205833-1/oxidized/TURBOMOLE-9032121-1",
    ("OmcS", "504A"): _S / "504A/TURBOMOLE-8205890-1/oxidized/TURBOMOLE-9032123-1",
    ("OmcS", "505A"): _S / "505A/TURBOMOLE-8205917-1/oxidized/TURBOMOLE-9032124-1",
    ("OmcS", "506A"): _S / "506A/TURBOMOLE-8715703-1/oxidized/TURBOMOLE-9032443-1",
    ("OmcS", "506C"): _S / "506C/TURBOMOLE-8205958-1/oxidized/TURBOMOLE-9032444-1",
    # OmcZ (PDB 7LQ5)
    ("OmcZ", "301C"): _Z / "301C/TURBOMOLE-8220777-1/oxidized/TURBOMOLE-8885966-1",
    ("OmcZ", "302B"): _Z / "302B/TURBOMOLE-8220953-1/oxidized/TURBOMOLE-8886085-1",
    ("OmcZ", "302C"): _Z / "302C/TURBOMOLE-8220918-1/oxidized/TURBOMOLE-8886086-1",
    ("OmcZ", "303C"): _Z / "303C/TURBOMOLE-8221091-1/oxidized/TURBOMOLE-8886090-1",
    ("OmcZ", "304C"): _Z / "304C/TURBOMOLE-8221110-1/oxidized/TURBOMOLE-8886095-1",
    ("OmcZ", "305C"): _Z / "305C/TURBOMOLE-8221142-1/oxidized/TURBOMOLE-8886097-1",
    ("OmcZ", "306C"): _Z / "306C/TURBOMOLE-8221153-1/oxidized/TURBOMOLE-8886100-1",
    ("OmcZ", "307C"): _Z / "307C/TURBOMOLE-8221213-1/oxidized/TURBOMOLE-8886104-1",
    ("OmcZ", "308C"): _Z / "308C/TURBOMOLE-8221238-1/oxidized/TURBOMOLE-8886105-1",
}

# OmcS 503A/504A: the published OmcS IR/RAM notebooks (and OmcS_Fe3.py, via the
# 'fe3_avoid_vdw' JSON block) used re-optimised geometries from noCOO_avoid_vdW_contact/.
# They are kept as separately labelled entries so both versions can go in the SI.
ALT_RUNS = {
    ("OmcS", "503A-vdW"): _SV / "503A/TURBOMOLE-7917269-1/oxidized/TURBOMOLE-9315450-1",
    ("OmcS", "504A-vdW"): _SV / "504A/TURBOMOLE-7917261-1/oxidized/TURBOMOLE-9275617-1",
}

ALL_RUNS = {**RUNS, **ALT_RUNS}

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import site_map  # noqa: E402  -> "main-text: site" numbering

# wire (site) order; primed periodic copies included
ORDER = {p: site_map.order(p) for p in ("OmcE", "OmcS", "OmcZ")}
