#!/usr/bin/env python
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = next(p for p in Path(__file__).resolve().parents if (p / "Post-processing_DFT").is_dir())  # repository root
# trajectories (*.npy, ~100 GB) are not in the repository; the cached
# omcz_path_currents_180-200ps*.csv next to this script are used unless --recompute
SRC = REPO / "Lindblad_Dynamics" / "RZB_model" / "OmcZ" / "Path_Test"
OUT = Path(__file__).resolve().parent
HBAR = 0.6582119569
V = {"23": 15.22, "34": 3.80, "45": 4.05, "35": 18.71, "56": 5.33}
# couplings switched off in each variant (as in the path-test drivers)
OFF = {"both": (), "short": ("34", "45"), "long": ("35",)}
VARIANTS = {"both": "OmcZ", "short": "short", "long": "long"}
VCOL = {"both": "#0000D5", "short": "#6a6aff", "long": "#000066"}
VLS = {"both": "-", "short": "--", "long": ":"}
GAMMAS = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0,
          16.0, 17.0, 18.0, 19.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0,
          70.0, 75.0, 80.0, 85.0, 90.0, 95.0, 100.0]
ROWS = np.arange(180000, 200001, 100) # 180-200 ps
NCELL = 16 # 128 sites / 8
# The start site is site 1 of cell 8. In cells 7 and 8 the flow reverses direction and the local
# density is falling, so site 4 drains back into site 3; those cells are left out of the averages
# due to not changing the figure qualitatively but drastically decreasing visibility of the results.
FLANK = [c for c in range(NCELL) if c not in (7, 8)]


def idx(cell, site):
    return 8 * cell + site - 1


def load(variant, gamma):
    stem = SRC / f"{VARIANTS[variant]}_{gamma}_0.0_0.005_0"
    pop = np.load(f"{stem}.npy", mmap_mode="r")
    o1 = np.load(f"{stem}_1.npy", mmap_mode="r")
    o2 = np.load(f"{stem}_2.npy", mmap_mode="r")
    return pop, o1, o2


def bond_currents(o1, o2, rows, variant):
    """J[bond][row, cell]; o1[:, k] = rho_{k-1,k}, o2[:, k] = rho_{k-1,k+1} (column 0 = time)."""
    J = {}
    for b, (a, off) in {"23": (2, 1), "34": (3, 1), "45": (4, 1), "35": (3, 2), "56": (5, 1)}.items():
        cols = [idx(c, a) + 1 for c in range(NCELL)]
        src = o1 if off == 1 else o2
        valid = [k for k in cols if k < src.shape[1]]
        im = np.asarray(src[rows][:, valid]).imag
        J[b] = (0.0 if b in OFF[variant] else 2 * V[b] / HBAR) * im
    return J


def cell_weights(pop, rows, include_center=False):
    """w[row, cell] = population on sites 2, 3, 4, 5 of the cell (site 4 is empty when uncoupled)."""
    p = np.asarray(pop[rows][:, 1:-1]).real
    w = np.stack([p[:, [idx(c, s_) for s_ in (2, 3, 4, 5)]].sum(axis=1) for c in range(NCELL)], axis=1)
    if not include_center:
        w[:, [7, 8]] = 0.0
    return w, p


def mask_5pct(j23, include_center=False): # Not used but still kept
    """Old rule: |J_23| above 5% of the chain-wide max |J_23| at that time (0/1 weights)."""
    jmax = np.abs(j23).max(axis=1, keepdims=True)
    m = ((np.abs(j23) > 0.05 * jmax) & (jmax > 0)).astype(float)
    if not include_center:
        m[:, [7, 8]] = 0.0
    return m


def window_stats(variant, gamma, criterion="pop"):
    """Ratios over 180-200 ps: sum(w * J_b * sign(J_23)) / sum(w * |J_23|), summed over rows and
    cells, w = population weights ("pop") or the 0/1 mask of the 5% rule ("5pct"); cells 7-8 out."""
    pop, o1, o2 = load(variant, gamma)
    J = bond_currents(o1, o2, ROWS, variant)
    j23 = J["23"]
    w_pop, p = cell_weights(pop, ROWS)
    w = w_pop if criterion == "pop" else mask_5pct(j23)
    sgn = np.sign(j23)
    r = {b_: (J[b_] * sgn * w).sum() / (np.abs(j23) * w).sum() for b_ in ("34", "45", "35")}
    site4 = p[:, [idx(c, 4) for c in range(NCELL)]].sum(axis=1) / p.sum(axis=1)
    r["site4"] = site4.mean()
    return r


def cell_averaged_currents(variant, gamma, rows, include_center=False, criterion="pop"):
    """Weighted mean over cells of J_b * sign(J_23) at every row; weights as in window_stats.
    "pop": population on sites 2-5 (smooth, no threshold). "5pct": old rule (plain mean over the
    selected cells; jumps whenever a cell crosses the threshold). Returns {bond: array over rows}."""
    pop, o1, o2 = load(variant, gamma)
    J = bond_currents(o1, o2, rows, variant)
    w = cell_weights(pop, rows, include_center)[0] if criterion == "pop" else mask_5pct(J["23"], include_center)
    sgn = np.sign(J["23"])
    wsum = w.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return {b_: np.where(wsum > 0, (J[b_] * sgn * w).sum(axis=1) / wsum, np.nan)
                for b_ in ("23", "35", "34", "45")}


def window_table(criterion="pop", recompute=False):
    """Window ratios per variant and gamma, cached in a CSV per criterion (rerun with --recompute)."""
    csv_path = OUT / ("omcz_path_currents_180-200ps_popweighted.csv" if criterion == "pop"
                      else "omcz_path_currents_180-200ps.csv")
    if csv_path.exists() and not recompute:
        res = {v: {} for v in VARIANTS}
        for line in csv_path.read_text().splitlines()[1:]:
            v, g, j35, j34, j45, s4 = line.split(",")
            res[v][float(g)] = {"35": float(j35), "34": float(j34), "45": float(j45), "site4": float(s4)}
        return res
    res = {v: {g: window_stats(v, g, criterion) for g in GAMMAS} for v in VARIANTS}
    with open(csv_path, "w") as f:
        f.write("variant,gamma_ps-1,J35_over_J23,J34_over_J23,J45_over_J23,site4_population_fraction\n")
        for v in VARIANTS:
            for g in GAMMAS:
                r = res[v][g]
                f.write(f"{v},{g},{r['35']:.6g},{r['34']:.6g},{r['45']:.6g},{float(r['site4']):.6g}\n")
    return res


# Styles kept consistent with other figures: the path variant is the line
# style, the bond is the color (rho_34 blue, rho_45 green, rho_35 cyan), OmcZ is #0000D5.
# J_23 has no counterpart in Fig. 4 and is drawn in black.
LS = {"both": "-", "short": "--", "long": ":"}
VNAME = {"both": "Both Paths", "short": "Short Path", "long": "Long Path"}
BCOL = {"23": "black", "34": "blue", "45": "green", "35": "cyan"}
OMCZ = "#0000D5"
CELL = 10 # repeats shown in the time traces: two repeats right of the starting one
INK, INK2 = "#0b0b0b", "#52514e"
plt.rcParams.update({
    "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300,
    "pdf.fonttype": 42, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.labelcolor": INK, "legend.frameon": False,
})


def letter(ax, k):
    ax.text(0.0, 1.04, f"{'abcdefgh'[k]})", transform=ax.transAxes, fontsize=8.5,
            fontweight="bold", color=INK, ha="left", va="bottom")


def main(include_center=False, criterion="pop"):
    from matplotlib.lines import Line2D
    res = window_table(criterion, recompute="--recompute" in sys.argv)
    g = np.array(GAMMAS)
    lw = 1.3
    fig = plt.figure(figsize=(7.2, 8.0))
    gs = fig.add_gridspec(4, 6, height_ratios=[1.15, 0.10, 1, 1], hspace=0.42, wspace=0.9)
    ax_a, ax_b = fig.add_subplot(gs[0, 0:3]), fig.add_subplot(gs[0, 3:6])

    # a) where the current entering site 3 goes: every bond that exists in each variant
    BONDS = {"both": ("35", "34", "45"), "short": ("35",), "long": ("34", "45")}
    h = []
    for v in VARIANTS:
        for b_ in BONDS[v]:
            ln, = ax_a.plot(g, [res[v][x][b_] for x in GAMMAS], color=BCOL[b_], ls=LS[v], lw=lw,
                            label=f"{VNAME[v]}: $J_{{{b_[0]}{b_[1]}}}/J_{{23}}$")
            h.append(ln)
    for y in (0, 1):
        ax_a.axhline(y, color="0.75", lw=0.5, zorder=0)
    ax_a.set_xlabel(r"Dephasing rate $\gamma$ (ps$^{-1}$)")
    ax_a.set_ylabel(r"Fraction of $J_{23}$")
    ax_a.legend(handles=h, fontsize=6.0, loc="center right", handlelength=2.2, labelspacing=0.35)

    # b) population of site 4
    for v in VARIANTS:
        ax_b.plot(g, [res[v][x]["site4"] for x in GAMMAS], color=OMCZ, ls=LS[v],
                  lw=lw * (1.8 if v == "both" else 1), label=VNAME[v])
    ax_b.axhline(1 / 8, color="0.75", lw=0.5, zorder=0)
    ax_b.set_ylim(-0.006, 0.15)
    ax_b.set_xlabel(r"Dephasing rate $\gamma$ (ps$^{-1}$)")
    ax_b.set_ylabel(r"$\rho_4$")
    ax_b.legend(fontsize=6.5, loc="center right", handlelength=2.2)
    letter(ax_a, 0); letter(ax_b, 1)

    # c-h) cell-averaged, sign-aligned bond currents over the whole run (0-200 ps)
    # every 0.01 ps up to 10 ps (fast early dynamics), every 0.1 ps after
    rows = np.unique(np.concatenate([np.arange(0, 10001, 10), np.arange(10000, 200001, 100)]))
    t = rows * 0.001
    axs = np.empty((2, 3), dtype=object)
    ylims = [(0.0, 0.0), (0.0, 0.0)]
    for r, gamma in enumerate((10.0, 100.0)):
        for c, v in enumerate(VARIANTS):
            ax = fig.add_subplot(gs[2 + r, 2 * c:2 * c + 2],
                                 sharey=axs[r, 0] if c else None, sharex=axs[0, 0] if (r or c) else None)
            axs[r, c] = ax
            avg = cell_averaged_currents(v, gamma, rows, include_center, criterion)
            for b in ("23", "35", "34", "45"):
                ax.plot(t, avg[b] * 1e3, color=BCOL[b], ls=LS[v], lw=lw)
            ax.axhline(0, color="0.75", lw=0.5, zorder=0)
            ax.set_xlim(0, 200); ax.set_xticks([0, 50, 100, 150, 200])
            if not include_center:
                # inset in the empty top-right corner: the last 20 ps, own y scale
                ins = ax.inset_axes([0.56, 0.58, 0.41, 0.37])
                late = t >= 180.0
                for b in ("23", "35", "34", "45"):
                    ins.plot(t[late], avg[b][late] * 1e3, color=BCOL[b], ls=LS[v], lw=0.9)
                ins.axhline(0, color="0.75", lw=0.4, zorder=0)
                ins.set_xlim(180, 200); ins.set_xticks([180, 190, 200])
                ins.tick_params(labelsize=5, length=2, pad=1)
                ins.set_title("180-200 ps", fontsize=5.5, pad=2)
            if include_center:
                # the first ps next to the start site reaches ~1 ps^-1 and would flatten the panel:
                # clip the y axis to the range reached after 5 ps
                late = t >= 5.0
                vals = np.concatenate([avg[b_][late] for b_ in ("23", "35", "34", "45")]) * 1e3
                lo, hi = np.nanmin(vals), np.nanmax(vals)
                ylims[r] = (min(ylims[r][0], lo), max(ylims[r][1], hi))
            if c == 0:
                ax.set_ylabel(r"Current ($10^{-3}$ ps$^{-1}$)")
            else:
                plt.setp(ax.get_yticklabels(), visible=False)
            if r == 1:
                ax.set_xlabel("Time (ps)")
            else:
                plt.setp(ax.get_xticklabels(), visible=False)
            letter(ax, 2 + 3 * r + c)
    if include_center:
        for r in range(2):
            lo, hi = ylims[r]; pad = 0.08 * (hi - lo)
            axs[r, 0].set_ylim(lo - pad, hi + pad)
    else:
        for r in range(2):
            # headroom above the curves so the 0-20 ps insets sit in empty space
            lo, hi = axs[r, 0].get_ylim()
            axs[r, 0].set_ylim(lo, lo + 1.35 * (hi - lo))
    hb = [Line2D([], [], color=BCOL[b], lw=lw, label=f"$J_{{{b[0]}{b[1]}}}$") for b in ("23", "35", "34", "45")]
    top = axs[0, 0].get_position().y1
    fig.legend(handles=hb, loc="lower center", ncol=4, fontsize=6.5, handlelength=2.2,
               bbox_to_anchor=(0.5, top + 0.018))
    # thin separator between the gamma-dependence block and the time traces
    ysep = (ax_a.get_position().y0 + top) / 2 - 0.004
    fig.add_artist(Line2D([0.06, 0.96], [ysep, ysep], color=INK2, lw=0.6, transform=fig.transFigure))
    for ext in ("pdf", "png"):
        stem = "omcz_path_currents" + ("_5pct" if criterion == "5pct" else "") + ("_with_center" if include_center else "")
        fig.savefig(OUT / f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)
    for v in VARIANTS:
        for gg in (10.0, 50.0, 100.0):
            r_ = res[v][gg]
            print(f"{v:5s} g={gg:5.1f}  J35/J23={r_['35']:.3f}  J34/J23={r_['34']:.3f}  "
                  f"J45/J23={r_['45']:.3f}  site4={float(r_['site4']):.4f}")


if __name__ == "__main__":
    for crit in ("pop", "5pct"): # population-weighted (current) and the old 5% rule (comparison)
        main(include_center=False, criterion=crit) # cells 7-8 next to the start excluded (with 180-200 ps insets)
        if "--with-center" in sys.argv:
            main(include_center=True, criterion=crit) # cells 7-8 included in panels c-h (no insets)
