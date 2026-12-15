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
sys.path.insert(0, str(REPO / "Post-processing_DFT" / "vibrational_analysis"))
from heme_runs import site_map

HERE = Path(__file__).resolve().parent
DATA = REPO / "Post-processing_DFT" / "vibrational_analysis" / "data"
FIGS = HERE / "figures"
CURVE, STICK, INK = "#e3120b", "#000000", "#0b0b0b"
XLIMS, XBREAK = (0, 3800), (1800, 2800)

# (label, window low, window high, kind): "peak" -> number above the local maximum,
# "brace" -> curly brace spanning the window with the number above it.
# Windows and peaks were read off the original pre-annotated figure.
PEAKS = [("1", 380, 480, "peak"), ("2", 600, 660, "peak"), ("3", 720, 790, "peak"),
         ("4", 840, 900, "peak"), ("5", 940, 1000, "peak"), ("6", 1015, 1135, "brace"),
         ("7", 1140, 1190, "peak"), ("8", 1260, 1310, "peak"), ("9", 1370, 1410, "peak"),
         ("10", 1440, 1490, "peak"), ("11", 1560, 1600, "peak"), ("12", 1650, 1760, "brace"),
         ("13", 3030, 3090, "peak"), ("14", 3140, 3200, "peak"), ("15", 3290, 3340, "peak"),
         ("16", 3650, 3710, "peak")]

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 12, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "axes.linewidth": 1.0, "xtick.major.width": 1.0, "savefig.dpi": 300, "pdf.fonttype": 42,
})


def curly_brace(ax, x0, x1, y, h, lw=1.0):
    """Horizontal curly brace from x0 to x1 at height y, tip pointing up by h (data units)."""
    k = 18.0
    t = np.linspace(0, 1, 120)
    half = 1 / (1 + np.exp(-k * t)) + 1 / (1 + np.exp(-k * (t - 1))) - 0.5   # 0 -> 1
    xl = x0 + t * (x1 - x0) / 2
    xs = np.concatenate([xl, x1 - t[::-1] * (x1 - x0) / 2])
    ys = np.concatenate([half, half[::-1]])
    ax.plot(xs, y + h * ys, color=INK, lw=lw, clip_on=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--protein", default="OmcE")
    ap.add_argument("--heme", default="303D")
    args = ap.parse_args()
    spec = pd.read_csv(DATA / f"{args.protein}_{args.heme}_spectra.csv")
    modes = pd.read_csv(DATA / f"{args.protein}_{args.heme}_modes.csv")
    modes = modes[modes.freq > 0]                    # imaginary modes are not plotted
    x, y = spec["wavenumber_cm-1"].to_numpy(), spec["IR_rel"].to_numpy()
    fx, fy = modes.freq.to_numpy(), modes.ir_rel.to_numpy()

    fig = plt.figure(figsize=(6.5, 5.0))
    w1, w2 = XBREAK[0] - XLIMS[0], XLIMS[1] - XBREAK[1]
    gs = fig.add_gridspec(1, 2, width_ratios=[w1, w2], wspace=0.03)
    a1 = fig.add_subplot(gs[0])
    a2 = fig.add_subplot(gs[1], sharey=a1)
    a1.set_xlim(XLIMS[0], XBREAK[0])
    a2.set_xlim(XBREAK[1], XLIMS[1])
    for a in (a1, a2):
        a.vlines(fx, 0, fy, color=STICK, lw=0.6, alpha=0.75, zorder=2)
        a.plot(x, y, color=CURVE, lw=2.0, zorder=3)
        a.tick_params(axis="y", left=False, labelleft=False)
    a1.spines.right.set_visible(False)
    a2.spines.left.set_visible(False)
    d = 0.6                                           # break marks
    kw = dict(marker=[(-1, -d), (1, d)], markersize=9, linestyle="none", color=INK,
              mec=INK, mew=1.0, clip_on=False)
    for a, xs in ((a1, 1), (a2, 0)):
        a.plot([xs, xs], [0, 1], transform=a.transAxes, **kw)
    a1.set_xticks(np.arange(0, XBREAK[0] + 1, 200))
    a2.set_xticks(np.arange(3000, XLIMS[1] + 1, 200))
    a1.set_ylim(0, 1.12)
    a1.set_ylabel("Relative intensity")
    fig.supxlabel("Wavenumber (cm$^{-1}$)", fontsize=12, y=0.01)

    pad, h = 0.025, 0.025
    for lab, lo, hi, kind in PEAKS:
        ax = a1 if hi <= XBREAK[0] else a2
        m = (x >= lo) & (x <= hi)
        ms = (fx >= lo) & (fx <= hi)
        top = max(y[m].max(), fy[ms].max() if ms.any() else 0)
        if kind == "peak":
            xp = x[m][np.argmax(y[m])]
            ax.text(xp, top + pad, f"{lab}.", ha="center", va="bottom", fontsize=12, color=INK)
        else:
            curly_brace(ax, lo, hi, top + pad, h)
            ax.text((lo + hi) / 2, top + pad + h + 0.008, f"{lab}.", ha="center",
                    va="bottom", fontsize=12, color=INK)

    FIGS.mkdir(exist_ok=True)
    stem = FIGS / f"IR_annotated_{args.protein}_{args.heme}"
    for ext in ("pdf", "png"):
        fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
    print(f"wrote {stem}.pdf/.png  ({args.protein} site {site_map.site(args.protein, args.heme)})")


if __name__ == "__main__":
    main()
