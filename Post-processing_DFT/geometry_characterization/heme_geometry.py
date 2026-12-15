#!/usr/bin/env python
import argparse
import json
from pathlib import Path

import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
import site_map  # noqa: E402  main-text site numbering
REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
NG_DIR = REPO / "Post-processing_DFT" / "nuclear_geometry"
NG_FILES = {"OmcE": NG_DIR / "OmcE_7tfs_NG.json",
            "OmcS": NG_DIR / "OmcS_6ef8_NG.json",
            "OmcZ": NG_DIR / "OmcZ_7lq5_NG.json"}
BOHR2ANG = 0.529177  # distances.py

# --------------------------------------------------------------------------- feature metadata
# key: (label used in the original .out file, unit, kind) ; kind = length | angle | distortion
HEME_FEATURES = {
    "Fe_Na": ("Fe_Na", "length"), "Fe_Nb": ("Fe_Nb", "length"),
    "Fe_Nc": ("Fe_Nc", "length"), "Fe_Nd": ("Fe_Nd", "length"),
    "Fe_Ne21": ("Fe_Ne21", "length"), "Fe_Ne22": ("Fe_Ne22", "length"),
    "Cb_S1": ("Cb_S1", "length"), "Ch_S1": ("Ch_S1", "length"),
    "Cb_S2": ("Cb_S2", "length"), "Ch_S2": ("Ch_S2", "length"),
    "q": ("q", "length"), "q0": ("q0", "length"),
    "doming": ("Doming of HEC ring", "length"),
    "ruffling1": ("Ruffling 1 of HEC ring", "length"),
    "ruffling2": ("Ruffling 2 of HEC ring", "length"),
    "saddling": ("Saddling of HEC ring", "length"),
    "angle_S1": ("angle around Sulfur 1 (degrees)", "angle"),
    "angle_S2": ("angle around Sulfur 2 (degrees)", "angle"),
    "angle_HSDs_inHEC": ("angle between HSDs in HEC plane (degrees)", "angle"),
    "angle_HEC_HSD1": ("angle between HEC and HSD1 (degrees)", "angle"),
    "angle_HEC_HSD2": ("angle between HEC and HSD2 (degrees)", "angle"),
    "angle_cc_COO": ("angle between Charge carrier and estimated net COO dipole", "angle"),
}
PAIR_FEATURES = {
    "Fe_Fe": ("Fe-Fe distance", "length"),
    "cnt_cnt": ("Centroid-Centroid distance", "length"),
    "HEC_HEC_angle": ("HEC-HEC angle", "angle"),
    "cc_cc_angle": ("Charge_carrier_orb angle (based on all rings)", "angle"),
    "orient_a1b1c2": ("a=1 b=1 c=2 ", "angle"),
    "orient_a1b2c2": ("a=1 b=2 c=2 ", "angle"),
    "orient_a2b1c1": ("a=2 b=1 c=1 ", "angle"),
    "orient_a2b2c1": ("a=2 b=2 c=1 ", "angle"),
    "min_dist_all": ("shortest inter-hemes (all)", "length"),
    "min_dist_heavy": ("shortest inter-hemes (not H)", "length"),
}
# Human-readable labels for tables/plots (Angstrom / degrees)
PRETTY = {
    "Fe_Na": r"Fe–N$_A$", "Fe_Nb": r"Fe–N$_B$", "Fe_Nc": r"Fe–N$_C$", "Fe_Nd": r"Fe–N$_D$",
    "Fe_Ne21": r"Fe–N$_{\epsilon2}$(His1)", "Fe_Ne22": r"Fe–N$_{\epsilon2}$(His2)",
    "Cb_S1": r"C$_\beta$–S(Cys1)", "Ch_S1": r"C$_{AB}$–S(Cys1)",
    "Cb_S2": r"C$_\beta$–S(Cys2)", "Ch_S2": r"C$_{AC}$–S(Cys2)",
    "q": r"$q$ (Fe–porphyrin centre)", "q0": r"$q_0$ (Fe out-of-plane)",
    "doming": "Doming", "ruffling1": "Ruffling 1", "ruffling2": "Ruffling 2",
    "saddling": "Saddling",
    "angle_S1": r"∠C$_{AB}$–S–C$_\beta$ (Cys1)", "angle_S2": r"∠C$_{AC}$–S–C$_\beta$ (Cys2)",
    "angle_HSDs_inHEC": "His–His (in heme plane)",
    "angle_HEC_HSD1": "Heme–His1", "angle_HEC_HSD2": "Heme–His2",
    "angle_cc_COO": "Charge carrier–COO dipole",
    "Fe_Fe": "Fe–Fe distance", "cnt_cnt": "Centroid–centroid distance",
    "HEC_HEC_angle": "Heme–heme angle", "HEC_HEC_angle_folded": "Heme–heme interplanar angle",
    "cc_cc_angle": "Charge-carrier angle", "cc_cc_angle_folded": "Charge-carrier angle (folded)",
    "orient_a1b1c2": "Normal(1)–Fe–Fe", "orient_a1b2c2": "Carrier(1)–Fe–Fe",
    "orient_a2b1c1": "Normal(2)–Fe–Fe", "orient_a2b2c1": "Carrier(2)–Fe–Fe",
    "min_dist_all": "Closest contact (all atoms)", "min_dist_heavy": "Closest contact (non-H)",
}


# --------------------------------------------------------------------------- helpers
def _unit(v):
    return v / np.linalg.norm(v)


def _angle(cosv):
    return float(np.degrees(np.arccos(np.clip(cosv, -1.0, 1.0))))


def _fold(deg):
    """Map an angle between two sign-ambiguous axes onto 0-90 deg."""
    d = deg % 180.0
    return min(d, 180.0 - d)


def load_ng(path):
    with open(path) as fp:
        return json.load(fp)


def heme_atoms(ng, heme, geometry="fe3_minimum_energy", avoid_vdw=False):
    """Return (xyz[N,3] in bohr, list of atom dicts with element/resname/resID/atomtype)
    and the geometry block actually used (OmcS_Fe3.py logic for avoid_vdw)."""
    block = geometry
    if (avoid_vdw and geometry == "fe3_minimum_energy" and "fe3_avoid_vdw" in ng
            and heme in ng["fe3_avoid_vdw"]["nuclear_geometry"]):
        block = "fe3_avoid_vdw"
    vals = ng[block]["nuclear_geometry"][heme]["values"]
    atoms = [{**v, **i} for v, i in zip(vals, ng["IDs"][heme])]
    xyz = np.array([[a["coord"]["x"], a["coord"]["y"], a["coord"]["z"]] for a in atoms])
    return xyz, atoms, block


# --------------------------------------------------------------------------- per heme
def heme_metrics(xyz, atoms):
    """All single-heme descriptors of OmcE_Fe3.py (lengths in bohr, angles in degrees) and
    the vectors needed for the pair metrics."""
    his, cys = [], []
    for a in atoms:  # first two distinct HSD / CYC residue IDs, in file order (resID1..4)
        if a["resname"] == "HSD" and a["resID"] not in his:
            his.append(a["resID"])
        if a["resname"] == "CYC" and a["resID"] not in cys:
            cys.append(a["resID"])
    if len(his) != 2 or len(cys) != 2:
        raise ValueError(f"expected 2 HSD and 2 CYC residues, got {his} / {cys}")

    def pos(atomtype, resname="HEC", resid=None):
        hits = [i for i, a in enumerate(atoms) if a["atomtype"] == atomtype and
                (a["resID"] == resid if resid is not None else a["resname"] == resname)]
        return xyz[hits[-1]]   # original loops keep the last match

    Fe = pos("FE")
    Na, Nb, Nc, Nd = (pos(t) for t in ("NA", "NB", "NC", "ND"))
    Ne2 = [pos("NE2", resid=r) for r in his]
    Ce1 = [pos("CE1", resid=r) for r in his]
    Cd2 = [pos("CD2", resid=r) for r in his]
    Cab, Cac = pos("CAB"), pos("CAC")
    Sg = [pos("SG", resid=r) for r in cys]
    Cb = [pos("CB", resid=r) for r in cys]

    m = {}
    for k, N in zip(("Fe_Na", "Fe_Nb", "Fe_Nc", "Fe_Nd", "Fe_Ne21", "Fe_Ne22"),
                    (Na, Nb, Nc, Nd, Ne2[0], Ne2[1])):
        m[k] = np.linalg.norm(N - Fe)
    m["Cb_S1"] = np.linalg.norm(Sg[0] - Cb[0])
    m["Ch_S1"] = np.linalg.norm(Sg[0] - Cab)
    m["Cb_S2"] = np.linalg.norm(Sg[1] - Cb[1])
    m["Ch_S2"] = np.linalg.norm(Sg[1] - Cac)

    cnt = (Na + Nb + Nc + Nd) / 4.0                                 # HEC_cnt
    m["q"] = np.linalg.norm(Fe - cnt)                               # HEC_q
    pv1_raw = ((Nd - Na) + (Nc - Nb)) / 2.0                         # HEC_plane_vec1
    pv2_raw = ((Nb - Na) + (Nc - Nd)) / 2.0                         # HEC_plane_vec2
    n = _unit(np.cross(pv1_raw, pv2_raw))                           # HEC_normal_vec
    m["q0"] = abs(np.dot(Fe - cnt, n))                              # HEC_q0

    inplane, his_cos = [], []
    for i in range(2):                                              # HSD{1,2}_plane_vec{1,2}
        v1 = _unit(Ce1[i] - Cd2[i])
        inplane.append(_unit(v1 - np.dot(v1, n) * n))
        v2 = _unit((Ce1[i] + Cd2[i]) / 2.0 - Ne2[i])
        his_cos.append(np.dot(v2, n))
    cos_hh = np.dot(inplane[0], inplane[1])                         # HSDs_inHEC_cos_angle
    sign = -1 if cos_hh < 0 else 1
    shared = _unit(inplane[0] + sign * inplane[1])                  # Heme_cc_vec2
    cc_normal = _unit(inplane[0] - sign * inplane[1])               # Heme_cc_vec3

    dome = ruf1 = ruf2 = sad = 0.0
    for a, r in zip(atoms, xyz):
        t = a["atomtype"]
        if a["resname"] != "HEC" or len(t) < 2 or t[1] not in "1234":
            continue
        s = np.dot(r - cnt, n)
        dome += s
        ruf1 += s if t[1] in "12" else -s
        ruf2 += s if t[1] in "23" else -s
        if len(t) > 2 and t[2] in "AC":
            sad += s
        elif len(t) > 2 and t[2] in "BD":
            sad -= s
    m.update(doming=dome, ruffling1=ruf1, ruffling2=ruf2, saddling=sad)

    m["angle_S1"] = _angle(np.dot(_unit(Sg[0] - Cab), _unit(Sg[0] - Cb[0])))
    m["angle_S2"] = _angle(np.dot(_unit(Sg[1] - Cac), _unit(Sg[1] - Cb[1])))
    m["angle_HSDs_inHEC"] = _angle(cos_hh)
    m["angle_HEC_HSD1"] = 90.0 - _angle(abs(his_cos[0]))
    m["angle_HEC_HSD2"] = 90.0 - _angle(abs(his_cos[1]))
    m["angle_cc_COO"] = _angle(np.dot(shared, _unit(pv2_raw)))
    vecs = dict(Fe=Fe, cnt=cnt, normal=n, shared=shared, cc_normal=cc_normal)
    return {k: float(v) for k, v in m.items()}, vecs


# --------------------------------------------------------------------------- pairs
def pair_metrics(v1, v2, xyz1, atoms1, xyz2, atoms2, ncontacts=5):
    ff = v2["Fe"] - v1["Fe"]
    d = np.linalg.norm(ff)
    m = {"Fe_Fe": d, "cnt_cnt": np.linalg.norm(v2["cnt"] - v1["cnt"]),
         "HEC_HEC_angle": _angle(np.dot(v1["normal"], v2["normal"])),
         "cc_cc_angle": _angle(np.dot(v1["cc_normal"], v2["cc_normal"])),
         "orient_a1b1c2": _angle(np.dot(v1["normal"], ff) / d),
         "orient_a1b2c2": _angle(np.dot(v1["shared"], ff) / d),
         "orient_a2b1c1": _angle(np.dot(v2["normal"], ff) / d),
         "orient_a2b2c1": _angle(np.dot(v2["shared"], ff) / d)}
    m["HEC_HEC_angle_folded"] = _fold(m["HEC_HEC_angle"])
    m["cc_cc_angle_folded"] = _fold(m["cc_cc_angle"])
    D = np.linalg.norm(xyz1[:, None, :] - xyz2[None, :, :], axis=-1)
    order = np.argsort(D, axis=None, kind="stable")
    i, j = np.unravel_index(order, D.shape)
    contacts = {"all": [], "heavy": []}
    for a, b in zip(i, j):
        rec = (float(D[a, b]), atoms1[a]["element"], atoms1[a]["atomtype"],
               atoms2[b]["element"], atoms2[b]["atomtype"])
        if len(contacts["all"]) < ncontacts:
            contacts["all"].append(rec)
        if atoms1[a]["element"] != "h" and atoms2[b]["element"] != "h":
            contacts["heavy"].append(rec)
        if len(contacts["all"]) >= ncontacts and len(contacts["heavy"]) >= ncontacts:
            break
    contacts["heavy"] = contacts["heavy"][:ncontacts]
    m["min_dist_all"] = contacts["all"][0][0]
    m["min_dist_heavy"] = contacts["heavy"][0][0]
    m["min_dist_all_atoms"] = "{} {} | {} {}".format(*contacts["all"][0][1:])
    m["min_dist_heavy_atoms"] = "{} {} | {} {}".format(*contacts["heavy"][0][1:])
    return {k: (float(v) if not isinstance(v, str) else v) for k, v in m.items()}, contacts


def pairs_from_json(ng):
    """geo_params.py: interchain pair(s) first, then the intrachain pairs along the wire."""
    names = list(ng.get("interchain_names", [])) + list(ng["pair_names"])
    return [(p.split("+")[0], p.split("+")[1], p in ng.get("interchain_names", []))
            for p in names]


# --------------------------------------------------------------------------- driver
def analyse(protein, path, geometry="fe3_minimum_energy", avoid_vdw=False):
    """Return (heme DataFrame, pair DataFrame, raw dict for .out writing). Lengths in bohr."""
    ng = load_ng(path)
    hemes = ng["site_names"]
    H, V, X, raw = [], {}, {}, {"hemes": {}, "pairs": []}
    for h in hemes:
        xyz, atoms, block = heme_atoms(ng, h, geometry, avoid_vdw)
        met, vec = heme_metrics(xyz, atoms)
        V[h], X[h] = vec, (xyz, atoms)
        H.append({"protein": protein, "heme": h, "geometry_block": block, **met})
        raw["hemes"][h] = met
    json_pairs = pairs_from_json(ng)
    for a, b, inter in json_pairs:          # JSON order/orientation: reproduces the .out files
        met, con = pair_metrics(V[a], V[b], *X[a], *X[b])
        raw["pairs"].append((a, b, met, con))
    # tables/plots: main-text site order, heme1 = lower site (orientation angles refer to it)
    inter_set = {frozenset((a, b)) for a, b, i in json_pairs if i}
    assert {frozenset(p) for p in site_map.PAIRS[protein]} == \
        {frozenset((a, b)) for a, b, _ in json_pairs}, f"{protein}: site_map pairs != JSON"
    P = []
    for a, b in site_map.PAIRS[protein]:
        met, _ = pair_metrics(V[a], V[b], *X[a], *X[b])
        P.append({"protein": protein, "sites": site_map.pair_label(protein, a, b),
                  "pair": f"{a}–{b}", "heme1": a, "heme2": b,
                  "interchain": frozenset((a, b)) in inter_set, **met})
    H = pd.DataFrame(H)
    H.insert(1, "site", [site_map.site(protein, h) for h in H.heme])
    H = H.set_index("heme").loc[site_map.order(protein)].reset_index()
    H = H[["protein", "site", "heme"] + [c for c in H.columns if c not in ("protein", "site", "heme")]]
    return H, pd.DataFrame(P), raw


def write_out_file(raw, json_label, fname):
    """Same text layout as the original OmcE_Fe3.py output (bohr / degrees)."""
    L = []
    for h, m in raw["hemes"].items():
        L += [f"For Fe(III) minimum energy {h} in {json_label}", "", "Bond lengths (bohrs)"]
        L += [f"{k} {m[k]}" for k in ("Fe_Na", "Fe_Nb", "Fe_Nc", "Fe_Nd", "Fe_Ne21",
                                       "Fe_Ne22", "Cb_S1", "Ch_S1", "Cb_S2", "Ch_S2")]
        L += ["", "Distance between Fe and HEC centers (bohrs)", f"q {m['q']}",
              "Iron out of plane distance (bohrs)", f"q0 {m['q0']}", "",
              "Distortions of HEC ring (bohrs)", f"Doming of HEC ring {m['doming']}",
              f"Ruffling 1 of HEC ring {m['ruffling1']}",
              f"Ruffling 2 of HEC ring {m['ruffling2']}",
              f"Saddling of HEC ring {m['saddling']}", ""]
        L += [f"{HEME_FEATURES[k][0]} {m[k]}" for k in
              ("angle_S1", "angle_S2", "angle_HSDs_inHEC", "angle_HEC_HSD1",
               "angle_HEC_HSD2", "angle_cc_COO")]
        L.append("")
    for a, b, m, con in raw["pairs"]:
        L += [f"For heme pair {a} {b}", f" in {json_label}", "",
              f"Fe-Fe distance {m['Fe_Fe']}", f"Centroid-Centroid distance {m['cnt_cnt']}", "",
              f"HEC-HEC angle {m['HEC_HEC_angle']}",
              f"Charge_carrier_orb angle (based on all rings) {m['cc_cc_angle']}", "",
              "heme (a) orientation angle (b) towards heme (c) (based on all rings):"]
        L += [f"{PAIR_FEATURES[k][0]} {m[k]}" for k in
              ("orient_a1b1c2", "orient_a1b2c2", "orient_a2b1c1", "orient_a2b2c1")]
        for tag, title in (("all", "shortest inter-hemes (all)"),
                           ("heavy", "shortest inter-hemes (not H)")):
            L += ["", title] + [f"{d} {e1} {t1} | {e2} {t2}" for d, e1, t1, e2, t2 in con[tag]]
        L.append("")
    Path(fname).write_text("\n".join(L) + "\n")


def to_angstrom(df, features):
    out = df.copy()
    for k, (_, kind) in features.items():
        if kind == "length" and k in out:
            out[k] = out[k] * BOHR2ANG
    return out


def run(geometry="fe3_minimum_energy", avoid_vdw=False, outdir=None):
    tag = geometry + ("_avoid_vdw" if avoid_vdw and geometry == "fe3_minimum_energy" else "")
    outdir = Path(outdir or HERE / "results" / tag)
    outdir.mkdir(parents=True, exist_ok=True)
    allH, allP = [], []
    for prot, path in NG_FILES.items():
        H, P, raw = analyse(prot, path, geometry, avoid_vdw)
        write_out_file(raw, f"../nuclear_geometry/{path.name}", outdir / f"{prot}_{geometry}.out")
        allH.append(H)
        allP.append(P)
    H = to_angstrom(pd.concat(allH, ignore_index=True), HEME_FEATURES)
    P = to_angstrom(pd.concat(allP, ignore_index=True), PAIR_FEATURES)
    H.to_csv(outdir / "heme_features_angstrom_degrees.csv", index=False, float_format="%.4f")
    P.to_csv(outdir / "pair_features_angstrom_degrees.csv", index=False, float_format="%.4f")
    return H, P, outdir


def main():
    ap = argparse.ArgumentParser(description='Per-heme and heme-pair geometry descriptors for every nuclear-geometry (NG) JSON file.')
    ap.add_argument("--geometry", default="fe3_minimum_energy",
                    choices=["fe3_minimum_energy", "crystal"])
    ap.add_argument("--avoid-vdw", action="store_true",
                    help="substitute the fe3_avoid_vdw geometries for OmcS 503A/504A, as "
                         "OmcS_Fe3.py did (default: noCOO_siteEnergy_IronIII geometries)")
    args = ap.parse_args()
    H, P, outdir = run(args.geometry, args.avoid_vdw)
    print(f"wrote {outdir}")
    with pd.option_context("display.width", 200, "display.max_columns", 30,
                           "display.precision", 3):
        print(P.drop(columns=["min_dist_all_atoms", "min_dist_heavy_atoms"]).to_string(index=False))


if __name__ == "__main__":
    main()
