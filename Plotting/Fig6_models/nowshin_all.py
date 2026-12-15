import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# Common parameters
hbar = 0.6582119569   # meV*ps
a = 8.0               # Angstrom
t_vals = np.linspace(0, 200, 1000)  # ps

# Energies and couplings
# 2-level
E0 = -17.60
E1 = 43.50
V01_2 = 4.66

# 3-level
energies_3 = np.array([-17.60, 43.50, 6.37], dtype=float)
V01_3 = 4.66
V12_3 = 13.72

# 4-level
energies_4 = np.array([-17.60, 43.50, 6.37, -32.27], dtype=float)
V01_4 = 4.66
V12_4 = 13.72
V23_4 = 1.21

# Functions
def omega(Ei, Ej):
    return (Ej - Ei) / hbar

def kappa(Vij, wij, gamma):
    return 2.0 * Vij**2 * gamma / (hbar**2 * (gamma**2 + wij**2))

# 2-level MSD
def MSD_2level(t, a, k):
    delta_rho = -np.exp(-2.0 * k * t)
    rho00 = (1.0 - delta_rho) / 2.0
    rho11 = (1.0 + delta_rho) / 2.0
    return a**2 * rho00 * rho11

# 3-level MSD
def MSD_3level(t, a, k1, k2):
    K = k1 + k2
    s = np.sqrt(k1**2 - k1*k2 + k2**2)

    lambda_plus = -K + s
    lambda_minus = -K - s

    u = (-1.0 + (2.0*k1 - k2)/s) / 6.0
    v = (-1.0 - (2.0*k1 - k2)/s) / 6.0

    alpha = -0.5 * (1.0 + k2/s)
    beta = -0.5 * (1.0 - k2/s)

    return a**2 * (
        2.0/3.0
        - u * np.exp(lambda_plus * t)
        - v * np.exp(lambda_minus * t)
        - alpha**2 * np.exp(2.0 * lambda_plus * t)
        - beta**2 * np.exp(2.0 * lambda_minus * t)
        - 2.0 * alpha * beta * np.exp(-2.0 * K * t)
    )

# 4-level MSD
def modal_coeffs(f0, fp0, fpp0, lambdas):
    coeffs = []
    for i in range(3):
        li = lambdas[i]
        others = [lambdas[j] for j in range(3) if j != i]
        lj, lk = others

        numerator = f0 * lj * lk - fp0 * (lj + lk) + fpp0
        denominator = (li - lj) * (li - lk)

        coeffs.append(numerator / denominator)

    return np.array(coeffs, dtype=float)

def MSD_4level_modal(t, a, lambdas, Y, Z):
    term_linear = np.sum((Z - 6.0 * Y) * np.exp(lambdas * t))
    term_square_diag = np.sum((Y**2) * np.exp(2.0 * lambdas * t))

    term_square_cross = 0.0
    for p in range(3):
        for q in range(p + 1, 3):
            term_square_cross += 2.0 * Y[p] * Y[q] * np.exp((lambdas[p] + lambdas[q]) * t)

    return (a**2 / 4.0) * (
        5.0 + term_linear - term_square_diag - term_square_cross
    )

# Compute all curves for a given gamma
def compute_all_curves(gamma):
    # 2-level
    w_2 = omega(E0, E1)
    k_2 = kappa(V01_2, w_2, gamma)
    msd_2 = np.array([MSD_2level(t, a, k_2) for t in t_vals])

    # 3-level
    w01_3 = omega(energies_3[0], energies_3[1])
    w12_3 = omega(energies_3[1], energies_3[2])

    k1_3 = kappa(V01_3, w01_3, gamma)
    k2_3 = kappa(V12_3, w12_3, gamma)

    msd_3 = np.array([MSD_3level(t, a, k1_3, k2_3) for t in t_vals])
    msd_3 = np.where(np.abs(msd_3) < 1e-12, 0.0, msd_3)

    # 4-level
    w01_4 = omega(energies_4[0], energies_4[1])
    w12_4 = omega(energies_4[1], energies_4[2])
    w23_4 = omega(energies_4[2], energies_4[3])

    k01_4 = kappa(V01_4, w01_4, gamma)
    k12_4 = kappa(V12_4, w12_4, gamma)
    k23_4 = kappa(V23_4, w23_4, gamma)

    b = 2.0 * (k01_4 + k12_4 + k23_4)
    c = 3.0 * k01_4 * k12_4 + 4.0 * k01_4 * k23_4 + 3.0 * k12_4 * k23_4
    d = 4.0 * k01_4 * k12_4 * k23_4

    lambdas_4 = np.roots([1.0, b, c, d])
    lambdas_4 = np.real_if_close(lambdas_4).astype(float)
    lambdas_4 = np.sort(lambdas_4)

    y0 = -3.0
    yp0 = 2.0 * k01_4
    ypp0 = 2.0 * k01_4 * (k12_4 - 2.0 * k01_4)

    z0 = -14.0
    zp0 = 4.0 * k01_4
    zpp0 = 4.0 * k01_4 * (3.0 * k12_4 - 2.0 * k01_4)

    Y_4 = modal_coeffs(y0, yp0, ypp0, lambdas_4)
    Z_4 = modal_coeffs(z0, zp0, zpp0, lambdas_4)

    msd_4 = np.array([MSD_4level_modal(t, a, lambdas_4, Y_4, Z_4) for t in t_vals])
    msd_4 = np.where(np.abs(msd_4) < 1e-12, 0.0, msd_4)

    return msd_2, msd_3, msd_4

# Calculate for gamma = 50 and 5
msd_2_50, msd_3_50, msd_4_50 = compute_all_curves(50.0)
msd_2_5, msd_3_5, msd_4_5 = compute_all_curves(5.0)

# Save CSV
df = pd.DataFrame({
    "time_ps": t_vals,
    "MSD_2level_gamma50_Angstrom2": msd_2_50,
    "MSD_2level_gamma5_Angstrom2": msd_2_5,
    "MSD_3level_gamma50_Angstrom2": msd_3_50,
    "MSD_3level_gamma5_Angstrom2": msd_3_5,
    "MSD_4level_gamma50_Angstrom2": msd_4_50,
    "MSD_4level_gamma5_Angstrom2": msd_4_5,
})

csv_filename = "combined_MSD_gamma50_gamma5_a8_title_legendfixed.csv"
df.to_csv(csv_filename, index=False)
print(f"CSV saved as: {csv_filename}")

# Plot
plt.figure(figsize=(10, 7))

line1, = plt.plot(t_vals, msd_2_50, linewidth=2.2, label=r"2-level, $\gamma=50$")
plt.plot(t_vals, msd_2_5, linestyle="--", linewidth=2.2, color=line1.get_color(), label=r"2-level, $\gamma=5$")

line2, = plt.plot(t_vals, msd_3_50, linewidth=2.2, label=r"3-level, $\gamma=50$")
plt.plot(t_vals, msd_3_5, linestyle="--", linewidth=2.2, color=line2.get_color(), label=r"3-level, $\gamma=5$")

line3, = plt.plot(t_vals, msd_4_50, linewidth=2.2, label=r"4-level, $\gamma=50$")
plt.plot(t_vals, msd_4_5, linestyle="--", linewidth=2.2, color=line3.get_color(), label=r"4-level, $\gamma=5$")

plt.xlabel("Time (ps)", fontsize=13)
plt.ylabel(r"MSD (Angstrom$^2$)", fontsize=13)
plt.title("MSD vs time for 2-, 3-, and 4-level models", fontsize=14)
plt.grid(True, linewidth=1.0, alpha=0.8)


# Legend placed in blank area
plt.legend(fontsize=10, loc="center", bbox_to_anchor=(0.78, 0.33), framealpha=0.95)

plt.tight_layout()

image_filename = "combined_MSD_gamma50_gamma5_a8_title_legendfixed.png"
plt.savefig(image_filename, dpi=300)
plt.show()

print(f"Image saved as: {image_filename}")
