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
from heme_runs import ORDER, RUNS, ALT_RUNS, site_map

HERE = Path(__file__).resolve().parent
DATA = REPO / "Post-processing_DFT" / "vibrational_analysis" / "data"
FIGS = HERE / "figures"

COLOR = {"IR": "#2a78d6", "Raman": "#eb6834"}
STICK = "#52514e"
INK = "#0b0b0b"

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "axes.spines.top": False, "savefig.dpi": 300, "pdf.fonttype": 42,
})

YCOL = {"IR": ("IR_rel", "ir_rel"), "Raman": ("Raman_rel", "raman_unpol_rel")}
YLABEL = {"IR": "Relative IR intensity", "Raman": "Relative Raman intensity"}


def load(prot, heme):
    return (pd.read_csv(DATA / f"{prot}_{heme}_spectra.csv"),
            pd.read_csv(DATA / f"{prot}_{heme}_modes.csv"))


def broken_axes(fig, gs_slot, xlims, xbreak):
    """Two side-by-side axes sharing y, widths proportional to the x ranges shown."""
    w1, w2 = xbreak[0] - xlims[0], xlims[1] - xbreak[1]
    sub = gs_slot.subgridspec(1, 2, width_ratios=[w1, w2], wspace=0.04)
    a1 = fig.add_subplot(sub[0])
    a2 = fig.add_subplot(sub[1], sharey=a1)
    a1.set_xlim(xlims[0], xbreak[0])
    a2.set_xlim(xbreak[1], xlims[1])
    a1.spines.right.set_visible(False)
    a2.spines.left.set_visible(False)
    a2.tick_params(left=False, labelleft=False)
    d = 0.6  # axis break marks size
    kw = dict(marker=[(-1, -d), (1, d)], markersize=7, linestyle="none", color=INK,
              mec=INK, mew=0.8, clip_on=False)
    a1.plot([1], [0], transform=a1.transAxes, **kw)
    a2.plot([0], [0], transform=a2.transAxes, **kw)
    a1.set_xticks(np.arange(xlims[0], xbreak[0] + 1, 200))
    a1.set_xticks(np.arange(xlims[0], xbreak[0] + 1, 100), minor=True)
    # first labelled tick right of the break is >= 200 cm^-1 past it, so the
    # labels either side of the break do not collide
    a2.set_xticks(np.arange(np.ceil((xbreak[1] + 1) / 200) * 200, xlims[1] + 1, 200))
    a2.set_xticks(np.arange(np.ceil(xbreak[1] / 100) * 100, xlims[1] + 1, 100), minor=True)
    for a in (a1, a2):
        a.tick_params(axis="x", labelrotation=0)
    return a1, a2


def draw(axes, spec, modes, kind, offset=0.0, sticks=True, lw=1.1):
    ccol, scol = YCOL[kind]
    real = modes[modes.freq > 0]
    for a in axes:
        if sticks:
            a.vlines(real.freq, offset, offset + real[scol], color=STICK, lw=0.5, alpha=0.6)
        a.plot(spec["wavenumber_cm-1"], spec[ccol] + offset, color=COLOR[kind], lw=lw)


def per_heme(prot, heme, xlims, xbreak):
    spec, modes = load(prot, heme)
    fig = plt.figure(figsize=(6.5, 4.6))
    gs = fig.add_gridspec(2, 1, hspace=0.32)
    for row, kind in enumerate(("IR", "Raman")):
        a1, a2 = broken_axes(fig, gs[row], xlims, xbreak)
        draw((a1, a2), spec, modes, kind)
        a1.set_ylim(0, 1.05)
        a1.set_yticks([0, 0.5, 1.0])
        a1.set_ylabel(YLABEL[kind])
        #a2.text(0.97, 0.95, kind, transform=a2.transAxes, va="top", ha="right",
        #        fontweight="bold", color=INK)
    fig.supxlabel("Wavenumber (cm$^{-1}$)", fontsize=9, y=0.02)
    vdw = " (avoid-vdW geometry)" if heme.endswith("-vdW") else ""
    fig.suptitle(f"{prot} site {site_map.site(prot, heme)} (heme {heme[:4]}){vdw}, Fe(III)",
                 fontsize=10, y=0.97)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{prot}_{heme}_IR_Raman.{ext}", bbox_inches="tight")
    plt.close(fig)


def stacked(prot, hemes, kind, xlims, xbreak):
    fig = plt.figure(figsize=(6.5, 0.6 + 0.75 * len(hemes)))
    gs = fig.add_gridspec(1, 1)
    a1, a2 = broken_axes(fig, gs[0], xlims, xbreak)
    for i, heme in enumerate(hemes):
        spec, modes = load(prot, heme)
        draw((a1, a2), spec, modes, kind, offset=i, lw=1.0)
        a1.axhline(i, color="#d8d7d3", lw=0.5, zorder=0)
        a2.axhline(i, color="#d8d7d3", lw=0.5, zorder=0)
    a1.set_ylim(0, len(hemes) + 0.05)
    a1.set_yticks(np.arange(len(hemes)) + 0.0)
    a1.set_yticklabels([f"{site_map.site(prot, h)} ({h})" for h in hemes])
    a1.tick_params(axis="y", length=0, pad=4)
    for lbl in a1.get_yticklabels():
        lbl.set_verticalalignment("bottom")
    a1.set_ylabel(f"{YLABEL[kind]}, offset by site")
    a1.set_xlabel("Wavenumber (cm$^{-1}$)", x=(xlims[1] - xlims[0] - (xbreak[1] - xbreak[0]))
                  / 2 / (xbreak[0] - xlims[0]))
    a1.set_title(f"{prot}: {kind} spectra of the Fe(III) hemes", fontsize=10, loc="left")
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{prot}_{kind}_stack.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--include-alt", action="store_true",
                    help="also plot OmcS 503A/504A avoid-vdW runs (per-heme figures)")
    ap.add_argument("--xlims", type=float, nargs=2, default=(0, 3800))
    ap.add_argument("--xbreak", type=float, nargs=2, default=(1900, 2800))
    args = ap.parse_args()
    FIGS.mkdir(exist_ok=True)
    runs = dict(RUNS)
    if args.include_alt:
        runs.update(ALT_RUNS)
    for prot, heme in runs:
        per_heme(prot, heme, args.xlims, args.xbreak)
    for prot, hemes in ORDER.items():
        for kind in ("IR", "Raman"):
            stacked(prot, hemes, kind, args.xlims, args.xbreak)
    print(f"figures written to {FIGS}")


if __name__ == "__main__":
    main()
