#!/usr/bin/env python
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import sys
REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
GEO_DIR = REPO / "Post-processing_DFT" / "geometry_characterization"
sys.path.insert(0, str(GEO_DIR))
import heme_geometry as hg

HERE = Path(__file__).resolve().parent
FIGS, TABS = HERE / "figures", HERE / "tables"
PROTEINS = ["OmcE", "OmcS", "OmcZ"]

# Protein colors exactly as in main-text (OmcE orange, OmcS green, OmcZ blue).
# Pre-optimisation bars use a desaturated, lighter version of the same hue.
import colorsys
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch

PCOLOR = {"OmcE": "#F27003", "OmcS": "#009522", "OmcZ": "#0000D5"}


def muted(c, sat=0.30, light=0.70):
    h, l, s_ = colorsys.rgb_to_hls(*to_rgb(c))
    return colorsys.hls_to_rgb(h, l + (light - l) * 0.6, s_ * sat)


GEOMS = {"crystal": ("pre-opt", "muted", None),
         "fe3_minimum_energy": ("post-opt", "full", None),
         "fe3_minimum_energy_avoid_vdw": ("post-opt (avoid-vdW)", "full", "////")}
INK, INK2, GRID, BAND = "#0b0b0b", "#52514e", "#e4e3df", "#ecebe7"

plt.rcParams.update({
    "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 6, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300,
    "pdf.fonttype": 42, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.labelcolor": INK, "legend.frameon": False,
})

PAIR_ORDER = ["Fe_Fe", "cnt_cnt", "HEC_HEC_angle", "HEC_HEC_angle_folded", "cc_cc_angle",
              "cc_cc_angle_folded", "orient_a1b1c2", "orient_a1b2c2", "orient_a2b1c1",
              "orient_a2b2c1", "min_dist_all", "min_dist_heavy"]
HEME_ORDER = list(hg.HEME_FEATURES)
# two measurements per row (left, right)
OVERVIEW_ROWS = {
    "heme_features_overview_structure": ("heme", [
        ("q", "q0"), ("ruffling1", "ruffling2"), ("doming", "saddling"),
        ("angle_S1", "angle_S2"), ("angle_HEC_HSD1", "angle_HEC_HSD2"),
        ("angle_HSDs_inHEC",)]),   # carrier-COO dipole angle dropped from the SI figure
    "heme_features_overview_bonds": ("heme", [
        ("Fe_Na", "Fe_Nb"), ("Fe_Nc", "Fe_Nd"), ("Fe_Ne21", "Fe_Ne22"),
        ("Cb_S1", "Cb_S2"), ("Ch_S1", "Ch_S2")]),
    "pair_features_overview": ("pair", [
        ("Fe_Fe", "cnt_cnt"), ("HEC_HEC_angle_folded", "cc_cc_angle_folded"),
        ("orient_a1b1c2", "orient_a2b1c1"), ("orient_a1b2c2", "orient_a2b2c1"),
        ("min_dist_all", "min_dist_heavy")]),
}
# column groups of the repository tables
HEME_OVERVIEW = {"bonds": ["Fe_Na", "Fe_Nb", "Fe_Nc", "Fe_Nd", "Fe_Ne21", "Fe_Ne22",
                           "Cb_S1", "Ch_S1", "Cb_S2", "Ch_S2"],
                 "structure": ["q", "q0", "doming", "ruffling1", "ruffling2", "saddling",
                               "angle_S1", "angle_S2", "angle_HSDs_inHEC", "angle_HEC_HSD1",
                               "angle_HEC_HSD2", "angle_cc_COO"]}
# axes without an intrinsic sign: plotted folded onto 0-90 deg (see SI)
FOLD = {"angle_HSDs_inHEC", "angle_cc_COO", "orient_a1b2c2", "orient_a2b2c1"}
GAP = 1.2  # empty x units between protein groups


def unit(feature):
    kind = {**hg.HEME_FEATURES, **hg.PAIR_FEATURES}.get(feature.replace("_folded", ""))[1]
    return "Å" if kind == "length" else "°"


# y-axis names without the explanatory parentheses of hg.PRETTY (those stay in the tables);
# parentheses that tell two panels apart (Cys1/Cys2, His1/His2, all atoms/non-H) are kept
AXIS_NAME = {"q": r"$q$", "q0": r"$q_0$", "angle_HSDs_inHEC": "His–His",
             "cc_cc_angle_folded": "Charge-carrier angle"}


def ylabel(feature, width=16):
    """Previous panel title as the y label, wrapped into short lines so it fits a short
    panel; the unit joins the last line when there is room."""
    import textwrap
    name, u = AXIS_NAME.get(feature, hg.PRETTY.get(feature, feature)), f"({unit(feature)})"
    plain = lambda t: t.replace("$", "").replace("_", "").replace("{", "").replace("}", "") \
        .replace("\\beta", "b").replace("\\epsilon", "e")
    lines = textwrap.wrap(name, width, break_long_words=False, break_on_hyphens=False)
    if len(plain(lines[-1])) + len(u) + 1 <= width + 2:
        lines[-1] += " " + u
    else:
        lines.append(u)
    return "\n".join(lines)


def load(geoms):
    out = {}
    for g in geoms:
        d = GEO_DIR / "results" / g
        if not (d / "pair_features_angstrom_degrees.csv").exists():
            hg.run("crystal" if g == "crystal" else "fe3_minimum_energy",
                   avoid_vdw=g.endswith("avoid_vdw"))
        out[g] = (pd.read_csv(d / "heme_features_angstrom_degrees.csv"),
                  pd.read_csv(d / "pair_features_angstrom_degrees.csv"))
    return out


# plotting
def values(df, feature, fold):
    v = df[feature].to_numpy(float)
    if fold and feature in FOLD:
        v = np.array([hg._fold(x) for x in v])
    return v


def bar_panel(ax, data, feature, level, show_xlabels=True, fold=True):
    """One measurement; the three proteins side by side on a single x axis."""
    idx = 1 if level == "pair" else 0
    geoms = list(data)
    nb = len(geoms)
    width = 0.84 / nb
    ref_all = data[geoms[0]][idx]
    ticks, labels, offset = [], [], 0.0
    for prot in PROTEINS:
        ref = ref_all[ref_all.protein == prot].reset_index(drop=True)
        x = offset + np.arange(len(ref))
        if level == "pair":
            for xi in x[ref["interchain"].to_numpy(bool)]:
                ax.axvspan(xi - 0.5, xi + 0.5, color=BAND, zorder=0, lw=0)
        for k, g in enumerate(geoms):
            d = data[g][idx]
            d = d[d.protein == prot].reset_index(drop=True)
            lab, shade, hatch = GEOMS[g]
            col = muted(PCOLOR[prot]) if shade == "muted" else PCOLOR[prot]
            ax.bar(x + (k - (nb - 1) / 2) * width, values(d, feature, fold),
                   width=width * 0.9, color=col, hatch=hatch, edgecolor="white" if hatch else None,
                   lw=0, zorder=3)
        ticks += list(x)
        labels += list(ref["sites"] if level == "pair" else ref["site"])
        if show_xlabels:
            ax.text(x.mean(), -0.30 if level == "pair" else -0.17, prot,
                    transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=7, color=INK)
        if prot != PROTEINS[-1]:   # thin black separator between proteins
            ax.axvline(x[-1] + 0.5 + GAP / 2, color="black", lw=0.6, zorder=5)
        offset = x[-1] + 1 + GAP
    ax.axhline(0, color=INK2, lw=0.6, zorder=4)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels if show_xlabels else [], rotation=90 if level == "pair" else 0,
                       ha="center", va="top")
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.7, offset - GAP - 0.3)
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_ylabel(ylabel(feature), fontsize=6.5, labelpad=2)


def legend_handles(data):
    hs = []
    for prot in PROTEINS:
        for g in data:
            lab, shade, hatch = GEOMS[g]
            col = muted(PCOLOR[prot]) if shade == "muted" else PCOLOR[prot]
            hs.append(Patch(facecolor=col, hatch=hatch, edgecolor="white" if hatch else col,
                            lw=0, label=f"{prot} {lab}"))
    return hs


def single_feature_figure(data, feature, level, outdir, fold=True):
    fig, ax = plt.subplots(figsize=(7.0, 2.4))
    bar_panel(ax, data, feature, level, fold=fold)
    hs = legend_handles(data)
    fig.legend(handles=hs, loc="lower center", ncol=len(hs), bbox_to_anchor=(0.5, 0.98),
               fontsize=6.5, handlelength=1.2, columnspacing=1.0)
    for ext in ("pdf", "png"):
        fig.savefig(outdir / f"{feature}.{ext}", bbox_inches="tight")
    plt.close(fig)


def overview_figure(data, rows, level, fname, fold=True):
    n = len(rows)
    rowh = 1.12 if level == "heme" else 1.22
    height = rowh * n + (0.75 if level == "heme" else 0.95)
    fig, axes = plt.subplots(n, 2, figsize=(7.2, height), squeeze=False,
                             gridspec_kw=dict(hspace=0.42, wspace=0.30))
    for r, pair in enumerate(rows):
        row_axes = list(axes[r])
        if len(pair) == 1: # single measurement: one panel of the same size, centred in the row
            p0, p1 = axes[r, 0].get_position(), axes[r, 1].get_position()
            x0 = 0.5 * (p0.x0 + p1.x1) - 0.5 * p0.width
            for a in row_axes:
                a.remove()
            row_axes = [fig.add_axes([x0, p0.y0, p0.width, p0.height])]
        for c, f in enumerate(pair):
            bar_panel(row_axes[c], data, f, level, show_xlabels=(r == n - 1), fold=fold)
        lo = min(a.get_ylim()[0] for a in row_axes); hi = max(a.get_ylim()[1] for a in row_axes)
        for c, a in enumerate(row_axes):
            a.set_ylim(lo, hi) # same scale for the two measurements of a row
            a.text(0.0, 1.04, f"{chr(97 + 2 * r + c)})", transform=a.transAxes,
                   fontsize=8.5, fontweight="bold", color=INK, ha="left", va="bottom")
    hs = legend_handles(data)
    fig.legend(handles=hs, loc="lower center", ncol=len(hs), fontsize=6.5, handlelength=1.2,
               columnspacing=1.0, bbox_to_anchor=(0.5, axes[0, 0].get_position().y1 + 0.022))
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{fname}.{ext}", bbox_inches="tight")
    plt.close(fig)


# tables (in case they're needed)
# compact LaTeX column headers (explained in the table captions)
TEX_SHORT = {
    "Fe_Fe": r"Fe--Fe\\(\AA)", "cnt_cnt": r"Cnt--Cnt\\(\AA)",
    "HEC_HEC_angle_folded": r"$\theta_\mathrm{hh}$\\($^\circ$)",
    "cc_cc_angle_folded": r"$\theta_\mathrm{cc}$\\($^\circ$)",
    "orient_a1b1c2": r"$\phi_{n1}$\\($^\circ$)", "orient_a1b2c2": r"$\phi_{c1}$\\($^\circ$)",
    "orient_a2b1c1": r"$\phi_{n2}$\\($^\circ$)", "orient_a2b2c1": r"$\phi_{c2}$\\($^\circ$)",
    "min_dist_all": r"$d_\mathrm{min}$\\all (\AA)", "min_dist_heavy": r"$d_\mathrm{min}$\\non-H (\AA)",
    "Fe_Na": r"Fe--N$_A$", "Fe_Nb": r"Fe--N$_B$", "Fe_Nc": r"Fe--N$_C$", "Fe_Nd": r"Fe--N$_D$",
    "Fe_Ne21": r"Fe--N$_{\epsilon}$\\His1", "Fe_Ne22": r"Fe--N$_{\epsilon}$\\His2",
    "Cb_S1": r"C$_\beta$--S\\Cys1", "Ch_S1": r"C$_{AB}$--S\\Cys1",
    "Cb_S2": r"C$_\beta$--S\\Cys2", "Ch_S2": r"C$_{AC}$--S\\Cys2",
    "q": r"$q$", "q0": r"$q_0$", "doming": "Dome", "ruffling1": r"Ruf.\\1",
    "ruffling2": r"Ruf.\\2", "saddling": "Sad.",
    "angle_S1": r"$\angle$CSC\\Cys1", "angle_S2": r"$\angle$CSC\\Cys2",
    "angle_HSDs_inHEC": r"His--His", "angle_HEC_HSD1": r"Heme--\\His1",
    "angle_HEC_HSD2": r"Heme--\\His2", "angle_cc_COO": r"Carrier--\\COO",
}


def _tex_escape(s):
    return str(s).replace("–", "--").replace("_", r"\_").replace("′", "$'$")


def latex_table(df, cols, idcols, caption, label, fname, fmt="{:.2f}"):
    def tex_label(c):
        if c in TEX_SHORT:
            return rf"\makecell{{{TEX_SHORT[c]}}}"
        lab = (hg.PRETTY.get(c, c).replace("–", "--").replace("∠", r"$\angle$")
               .replace(" (", r"\\("))
        u = unit(c).replace("°", r"$^\circ$").replace("Å", r"\AA")
        return rf"\makecell{{{lab}\\({u})}}"
    idname = {"protein": "Protein", "site": "Site", "sites": "Sites", "heme": "PDB heme",
              "pair": "PDB hemes"}
    head = " & ".join([idname.get(c, c) for c in idcols] + [tex_label(c) for c in cols])
    lines = [r"\begin{table}[htbp]", r"\centering", r"\footnotesize",
             rf"\caption{{{caption}}}", rf"\label{{{label}}}",
             r"\setlength{\tabcolsep}{4pt}",
             r"\begin{tabular}{" + "l" * len(idcols) + "r" * len(cols) + "}", r"\toprule",
             head + r" \\", r"\midrule"]
    prev = None
    for _, row in df.iterrows():
        if prev is not None and row["protein"] != prev:
            lines.append(r"\midrule")
        prev = row["protein"]
        ids = [_tex_escape(row[c]) for c in idcols]
        lines.append(" & ".join(ids + [fmt.format(row[c]) for c in cols]) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    Path(fname).write_text("\n".join(lines))


def write_tables(data):
    TABS.mkdir(exist_ok=True)
    for g, (H, P) in data.items():
        name = GEOMS[g][0]
        pair_cols = ["Fe_Fe", "cnt_cnt", "HEC_HEC_angle_folded", "cc_cc_angle_folded",
                     "orient_a1b1c2", "orient_a1b2c2", "orient_a2b1c1", "orient_a2b2c1",
                     "min_dist_all", "min_dist_heavy"]
        latex_table(P, pair_cols, ["protein", "sites", "pair"],
                    f"Geometric descriptors of neighbouring heme pairs ({name} geometries). "
                    r"Fe--Fe and Cnt--Cnt: Fe--Fe and porphyrin-centroid (mean of the four "
                    r"pyrrole N) distances. $\theta_\mathrm{hh}$ and $\theta_\mathrm{cc}$: "
                    r"angles between the two heme-plane normals and between the two "
                    r"charge-carrier vectors, folded onto 0--90$^\circ$ (the vectors have no "
                    r"intrinsic sign). $\phi_{n1}$, $\phi_{c1}$ ($\phi_{n2}$, $\phi_{c2}$): "
                    r"angle between the heme-plane normal or in-plane charge-carrier vector of "
                    r"heme 1 (2) and the Fe$_1\rightarrow$Fe$_2$ vector. $d_\mathrm{min}$: "
                    r"shortest interatomic distance between the two heme models, over all "
                    r"atoms and over non-hydrogen atoms. Primed sites: neighbouring protomer.",
                    f"tab:pairs_{g}", TABS / f"pair_features_{g}.tex")
        for part, cols in HEME_OVERVIEW.items():
            latex_table(H, cols, ["protein", "site", "heme"],
                        f"Single-heme descriptors ({name} geometries): "
                        + (r"bond lengths (\AA)." if part == "bonds" else
                           r"$q$: Fe--porphyrin-centroid distance; $q_0$: Fe out-of-plane "
                           r"displacement; doming, ruffling 1/2 and saddling: summed signed "
                           r"displacements of the porphyrin C$_\alpha$/C$_\beta$ atoms from "
                           r"the N$_4$ plane (all \AA). Angles ($^\circ$): C--S--C$_\beta$ "
                           r"thioether angles, angle between the two His planes projected on "
                           r"the heme plane, heme--His tilt angles, and angle between the "
                           r"charge-carrier vector and the estimated net propionate (COO) "
                           r"dipole direction."),
                        f"tab:heme_{part}_{g}", TABS / f"heme_features_{part}_{g}.tex",
                        fmt="{:.3f}")
        P.to_csv(TABS / f"pair_features_{g}.csv", index=False, float_format="%.4f")
        H.to_csv(TABS / f"heme_features_{g}.csv", index=False, float_format="%.4f")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--include-avoid-vdw", action="store_true")
    ap.add_argument("--features", nargs="*", help="only these single-feature figures")
    ap.add_argument("--no-fold", action="store_true",
                    help="plot sign-ambiguous angles on 0-180 deg instead of folding to 0-90")
    args = ap.parse_args()
    geoms = ["crystal", "fe3_minimum_energy"] + (
        ["fe3_minimum_energy_avoid_vdw"] if args.include_avoid_vdw else [])
    data = load(geoms)
    (FIGS / "pairs").mkdir(parents=True, exist_ok=True)
    (FIGS / "hemes").mkdir(parents=True, exist_ok=True)
    fold = not args.no_fold
    for f in PAIR_ORDER:
        if not args.features or f in args.features:
            single_feature_figure(data, f, "pair", FIGS / "pairs", fold)
    for f in HEME_ORDER:
        if not args.features or f in args.features:
            single_feature_figure(data, f, "heme", FIGS / "hemes", fold)
    for fname, (level, rows) in OVERVIEW_ROWS.items():
        overview_figure(data, rows, level, fname, fold)
    write_tables({g: data[g] for g in ("crystal", "fe3_minimum_energy")} if not
                 args.include_avoid_vdw else data)
    print(f"figures in {FIGS}, tables in {TABS}")


if __name__ == "__main__":
    main()
