import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# Styles
INK, INK2 = "#0b0b0b", "#52514e"
plt.rcParams.update({
    "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300,
    "pdf.fonttype": 42, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.labelcolor": INK, "legend.frameon": False,
})
LW = 1.2


def letter(ax, k):
    ax.text(0.0, 1.04, f"{'ab'[k]})", transform=ax.transAxes, fontsize=8.5,
            fontweight="bold", color=INK, ha="left", va="bottom")


# Create final combined figure directly
fig, (ax1, ax2) = plt.subplots(
    1, 2,
    figsize=(7.2, 2.6),
    constrained_layout=True
)

# Panel (a): Diffusion plot
df1 = pd.read_excel("sheet1.xlsx", sheet_name="Sheet1")
df1.columns = [str(c).strip() for c in df1.columns]

print("Diffusion columns found:")
print(df1.columns.tolist())

for col in df1.columns:
    df1[col] = pd.to_numeric(df1[col], errors="coerce")

x_col_1 = "Gamma (THz)"

plot_map = {
    "6": ("OmcS", "#009522"),
    "4": ("OmcE", "#F27003"),
    "D (cm²/s)": ("Site Energy 0 75 0 0", "#8E44AD"),
    "Unnamed: 4": ("Site Energy 0 100 0 100 0 100", "#52514e"),
}

if "Unnamed: 4" not in df1.columns and "D (cm²/s).1" in df1.columns:
    plot_map["D (cm²/s).1"] = plot_map.pop("Unnamed: 4")

for col, (label, color) in plot_map.items():
    if col not in df1.columns:
        print(f"Skipping missing diffusion column: {col}")
        continue

    temp = df1[[x_col_1, col]].dropna()

    ax1.plot(
        temp[x_col_1],
        temp[col] * 1e4,
        color=color,
        label=label,
        marker=".",
        linewidth=LW,
        markersize=2.5,
    )

ax1.set_xlabel("Dephasing Rate (THz)")
ax1.set_ylabel(r"D (cm$^{2}$/s) $\cdot$ 10$^{-4}$")

ax1.set_xlim(0.8, 100)
ax1.set_ylim(0, None)


letter(ax1, 0)

# First figure legend
ax1.legend(
    loc="center",
    bbox_to_anchor=(0.60, 0.65),
    fontsize=6.5,
    handlelength=2.2,
    labelspacing=0.35,
)


# Panel (b): Normalized MSD plot
# panel (b) now comes from all_corrected.py (one geometry, a = 8 A; every
# curve starts on site 0 = OmcE heme 1; "OMCE" = exact Lindblad, isolated 4-site OmcE chain).
df2 = pd.read_csv("MSD_models_corrected.csv")
x_col_2 = "time_ps"

levels = [
    {"name": "2-level", "color": "#b3b3b3",
     "gamma50": "MSD_rate_2_gamma50_Angstrom2", "gamma5": "MSD_rate_2_gamma5_Angstrom2"},
    {"name": "3-level", "color": "#8E44AD",
     "gamma50": "MSD_rate_3_gamma50_Angstrom2", "gamma5": "MSD_rate_3_gamma5_Angstrom2"},
    {"name": "4-level", "color": "#0b0b0b",
     "gamma50": "MSD_rate_4chain_gamma50_Angstrom2", "gamma5": "MSD_rate_4chain_gamma5_Angstrom2"},
    {"name": "OMCE", "color": "#F27003",
     "gamma50": "MSD_exact_4chain_gamma50_Angstrom2", "gamma5": "MSD_exact_4chain_gamma5_Angstrom2"},
]

for item in levels:
    name = item["name"]
    color = item["color"]
    col50 = item["gamma50"]
    col5 = item["gamma5"]

    if col50 not in df2.columns or col5 not in df2.columns:
        print(f"Skipping missing MSD columns for {name}")
        continue

    temp = df2[[x_col_2, col50, col5]].dropna()

    gamma50_final = temp[col50].iloc[-1]

    y50_norm = temp[col50] / gamma50_final
    y5_norm = temp[col5] / gamma50_final

    ax2.plot(
        temp[x_col_2],
        y50_norm,
        color=color,
        label=rf"{name}, $\gamma$ = 50",
        linestyle="solid",
        linewidth=LW,
    )

    ax2.plot(
        temp[x_col_2],
        y5_norm,
        color=color,
        label=rf"{name}, $\gamma$ = 5",
        linestyle="dotted",
        linewidth=LW,
    )

ax2.set_xlabel("Time (ps)")
ax2.set_ylabel("Normalized MSD")

ax2.set_xlim(0, 200)
ax2.set_ylim(0, 1.1)

ax2.set_xticks([0, 25, 50, 75, 100, 125, 150, 175, 200])
ax2.set_yticks(np.arange(0, 1.1, 0.2))



letter(ax2, 1)

ax2.legend(
    loc="center right",
    fontsize=6.0,
    handlelength=2.2,
    labelspacing=0.35,
)


# Saving final figure
fig.savefig(
    "final_combined_panel_a_b_corrected.png",
    dpi=300,
    transparent=False,
    bbox_inches="tight"
)

fig.savefig(
    "final_combined_panel_a_b_corrected.pdf",
    dpi=300,
    transparent=False,
    bbox_inches="tight"
)

