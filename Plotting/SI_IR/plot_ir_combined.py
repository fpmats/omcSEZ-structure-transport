#!/usr/bin/env python
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import sys
REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
sys.path.insert(0, str(REPO / "Post-processing_DFT" / "vibrational_analysis"))
from heme_runs import site_map

HERE = Path(__file__).resolve().parent
DATA = REPO / "Post-processing_DFT" / "vibrational_analysis" / "data"
FIGS = HERE / "figures"
PCOLOR = {"OmcE": "#F27003", "OmcS": "#009522", "OmcZ": "#0000D5"}   # main-text Fig. 5
STICK, INK = "#000000", "#0b0b0b"
XLIMS, XBREAK = (0, 3800), (1900, 2800)

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.9, "xtick.major.width": 0.9,
                     "xtick.labelsize": 6.5, "savefig.dpi": 300, "pdf.fonttype": 42})


def wire_sites(prot):
    """(site label, PDB heme) in wire order, including the periodic copy from the
    neighbouring chain (OmcE 4', OmcS 1', OmcZ 8')."""
    return [(site_map.site(prot, h), h) for h in site_map.order(prot)]


def broken_pair(fig, rect):
    """Two axes forming one broken-x panel inside rect = (left, bottom, width, height)."""
    l, b, w, h = rect
    gap = 0.008
    w1 = (w - gap) * (XBREAK[0] - XLIMS[0]) / ((XBREAK[0] - XLIMS[0]) + (XLIMS[1] - XBREAK[1]))
    a1 = fig.add_axes([l, b, w1, h])
    a2 = fig.add_axes([l + w1 + gap, b, w - w1 - gap, h], sharey=a1)
    a1.set_xlim(XLIMS[0], XBREAK[0])
    a2.set_xlim(XBREAK[1], XLIMS[1])
    a1.spines.right.set_visible(False)
    a2.spines.left.set_visible(False)
    for a in (a1, a2):
        a.tick_params(axis="y", left=False, labelleft=False)
    kw = dict(marker=[(-1, -0.8), (1, 0.8)], markersize=6, linestyle="none", color=INK,
              mec=INK, mew=0.9, clip_on=False)
    a1.plot([1, 1], [0, 1], transform=a1.transAxes, **kw)
    a2.plot([0, 0], [0, 1], transform=a2.transAxes, **kw)
    a1.set_xticks(np.arange(0, XBREAK[0], 400))
    a1.set_xticks(np.arange(0, XBREAK[0], 200), minor=True)
    a2.set_xticks(np.arange(3000, XLIMS[1] + 1, 400))
    a2.set_xticks(np.arange(2800, XLIMS[1] + 1, 200), minor=True)
    return a1, a2


def panel(fig, rect, prot, letter, xlabels):
    a1, a2 = broken_pair(fig, rect)
    sites = wire_sites(prot)
    n = len(sites)
    for i, (lab, heme) in enumerate(sites):
        off = n - 1 - i                                   # site 1 at the top
        spec = pd.read_csv(DATA / f"{prot}_{heme}_spectra.csv")
        modes = pd.read_csv(DATA / f"{prot}_{heme}_modes.csv")
        modes = modes[modes.freq > 0]
        for a in (a1, a2):
            a.vlines(modes.freq, off, off + modes.ir_rel, color=STICK, lw=0.4, alpha=0.6,
                     zorder=2)
            a.plot(spec["wavenumber_cm-1"], spec["IR_rel"] + off, color=PCOLOR[prot],
                   lw=1.1, zorder=3)
        a1.text(70, off + 0.12, lab, color=PCOLOR[prot], fontsize=8, fontweight="bold",
                ha="left", va="bottom")
    a1.set_ylim(0, n)
    if not xlabels:
        for a in (a1, a2):
            a.tick_params(axis="x", labelbottom=False)
    l, b, w, h = rect
    fig.text(l, b + h + 0.004, letter, ha="left", va="bottom", fontsize=10,
             fontweight="bold")
    return a1


def main():
    W, H = 7.0, 6.3 # figure dimensions (in inches)
    u = 0.40 / H # height of one heme, figure fraction
    bot, gap, colw = 0.075, 0.075, 0.405
    left_x, right_x = 0.075, 0.56
    ne, ns, nz = (len(wire_sites(p)) for p in ("OmcE", "OmcS", "OmcZ"))
    e_rect = (left_x, bot, colw, ne * u)
    s_rect = (left_x, bot + ne * u + gap, colw, ns * u)
    mid = (bot + s_rect[1] + s_rect[3]) / 2 # c) centred on the left column
    z_rect = (right_x, mid - nz * u / 2, colw, nz * u)
    fig = plt.figure(figsize=(W, H))
    panel(fig, s_rect, "OmcS", "a)", xlabels=False)
    panel(fig, e_rect, "OmcE", "b)", xlabels=True)
    panel(fig, z_rect, "OmcZ", "c)", xlabels=True)
    for x0, y0 in ((left_x, bot), (right_x, z_rect[1])):
        fig.text(x0 + colw / 2, y0 - 0.032, "Wavenumber (cm$^{-1}$)", ha="center",
                 va="top", fontsize=9)
    top_left = s_rect[1] + s_rect[3]
    fig.text(0.045, (bot + top_left) / 2, "Relative IR intensity", rotation=90,
             ha="center", va="center", fontsize=9)
    fig.text(right_x - 0.03, mid, "Relative IR intensity", rotation=90,
             ha="center", va="center", fontsize=9)
    FIGS.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"IR_combined.{ext}", bbox_inches="tight")
    print(f"wrote {FIGS / 'IR_combined.pdf'}")


if __name__ == "__main__":
    main()
