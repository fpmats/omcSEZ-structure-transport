import numpy as np
import pandas as pd
from scipy.linalg import expm

# Common parameters
hbar = 0.6582119569   # meV*ps
a = 8.0               # Angstrom, uniform spacing
t_vals = np.arange(0.0, 200.0 + 1e-9, 0.1)  # ps
GAMMAS = (50.0, 5.0)  # THz = ps^-1

# Energies and couplings (OmcE, sites 1-4 of the main text = 0-3 here)
energies_4 = np.array([-17.60, 43.50, 6.37, -32.27], dtype=float)  # meV
V01, V12, V23 = 4.66, 13.72, 1.21    # meV, intra-repeat bonds
V03_ring = 15.94                     # meV, OmcE interchain coupling (4 -> 1') closes the ring

# Functions
def omega(Ei, Ej):
    return (Ej - Ei) / hbar

def kappa(Vij, wij, gamma):
    return 2.0 * Vij**2 * gamma / (hbar**2 * (gamma**2 + wij**2))

# 2-level MSD (same as nowshin_all.py)
def MSD_2level(t, a, k):
    delta_rho = -np.exp(-2.0 * k * t)
    rho00 = (1.0 - delta_rho) / 2.0
    rho11 = (1.0 + delta_rho) / 2.0
    return a**2 * rho00 * rho11

# 3-level MSD (unchanged from nowshin_all.py)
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

# 4-level populations from the residue (Laplace) solution, SI Eqs. "Multilevel Residues"
# rho_n(t) = 1/4 + sum_p C_0n(lambda_p) / (lambda_p Q'(lambda_p)) exp(lambda_p t)
def Q_and_cofactors_4chain(k1, k2, k3):
    Q = [1.0, 2.0*(k1 + k2 + k3), 3.0*k1*k2 + 4.0*k1*k3 + 3.0*k2*k3, 4.0*k1*k2*k3]
    C = [lambda x: x**3 + (k1 + 2*k2 + 2*k3)*x**2 + (k1*k2 + 2*k1*k3 + 3*k2*k3)*x + k1*k2*k3,
         lambda x: k1*(x**2 + (k2 + 2*k3)*x + k2*k3),
         lambda x: k1*k2*(x + k3),
         lambda x: k1*k2*k3]
    return Q, C

def Q_and_cofactors_4ring(k1, k2, k3, k4):
    # k1 = kappa_01, k2 = kappa_12, k3 = kappa_23, k4 = kappa_03
    T = k1*k2*k3 + k1*k2*k4 + k1*k3*k4 + k2*k3*k4 # spanning-tree sum
    Q = [1.0, 2.0*(k1 + k2 + k3 + k4),
         3.0*(k1*k2 + k2*k3 + k3*k4 + k1*k4) + 4.0*(k1*k3 + k2*k4),
         4.0*T]
    C = [lambda x: x**3 + (k1 + 2*k2 + 2*k3 + k4)*x**2
                   + (k1*k2 + 2*k1*k3 + k1*k4 + 3*k2*k3 + 2*k2*k4 + k3*k4)*x + T,
         lambda x: k1*x**2 + (k1*k2 + 2*k1*k3 + k1*k4)*x + T,
         lambda x: (k1*k2 + k3*k4)*x + T,
         lambda x: k4*x**2 + (2*k2*k4 + k3*k4 + k1*k4)*x + T]
    return Q, C

def populations_residue(t, Q, C, N=4):
    lam = np.roots(Q) # the N-1 non-zero rates (all real, negative)
    lam = np.real_if_close(lam, tol=1e6).astype(float)
    dQ = np.polyder(np.array(Q))
    t = np.atleast_1d(t)
    rho = np.full((len(t), N), 1.0 / N)
    for lp in lam:
        w = np.exp(lp * t) / (lp * np.polyval(dQ, lp))
        for n in range(N):
            rho[:, n] += C[n](lp) * w
    return rho, lam

def msd_from_populations(rho, r):
    return rho @ r**2 - (rho @ r)**2

# Independent checks
def rate_matrix(N, bonds):
    L = np.zeros((N, N))
    for i, j, k in bonds:
        L[i, i] += k; L[j, j] += k; L[i, j] -= k; L[j, i] -= k
    return L

def rate_populations_expm(L, t, start=0):
    p0 = np.eye(L.shape[0])[start]
    return np.array([expm(-L * tt) @ p0 for tt in t])

def lindblad_populations(H, gamma, t, start=0):
    """Exact solution of the Lindblad-like equation (pure dephasing of every coherence)."""
    N = H.shape[0]
    I = np.eye(N)
    # row-major vectorization: vec(A rho B) = kron(A, B^T) vec(rho)
    Lv = -1j / hbar * (np.kron(H, I) - np.kron(I, H.T)) - gamma * np.diag((1.0 - I).ravel())
    rho0 = np.zeros((N, N), complex); rho0[start, start] = 1.0
    dt = t[1] - t[0]
    assert np.allclose(np.diff(t), dt)
    step = expm(Lv * dt)
    out = np.empty((len(t), N)); v = rho0.ravel()
    for i in range(len(t)):
        out[i] = np.real(np.diag(v.reshape(N, N)))
        v = step @ v
    return out

def tb_hamiltonian(E, bonds):
    H = np.diag(np.asarray(E, float)).astype(complex)
    for i, j, V in bonds:
        H[i, j] = H[j, i] = V
    return H

def check(name, x, y, tol):
    err = np.max(np.abs(x - y))
    print(f"  check {name:42s} max|diff| = {err:.2e}")
    if not err < tol:
        raise RuntimeError(f"check failed: {name}")

# Compute all curves for a given gamma
def compute_all_curves(gamma, verbose=True):
    E = energies_4
    k01 = kappa(V01, omega(E[0], E[1]), gamma)
    k12 = kappa(V12, omega(E[1], E[2]), gamma)
    k23 = kappa(V23, omega(E[2], E[3]), gamma)
    k03 = kappa(V03_ring, omega(E[0], E[3]), gamma)
    r = a * np.arange(4) # origin on the first site
    out = {}

    # rate equations (fast coherence relaxation)
    out["rate_2"] = MSD_2level(t_vals, a, k01)
    out["rate_3"] = MSD_3level(t_vals, a, k01, k12)
    Q, C = Q_and_cofactors_4chain(k01, k12, k23)
    rho4c, lam_c = populations_residue(t_vals, Q, C)
    out["rate_4chain"] = msd_from_populations(rho4c, r)
    Q, C = Q_and_cofactors_4ring(k01, k12, k23, k03)
    rho4r, lam_r = populations_residue(t_vals, Q, C)
    out["rate_4ring"] = msd_from_populations(rho4r, r)

    # exact Lindblad, electron starts on site 0
    chain = [(0, 1, V01), (1, 2, V12), (2, 3, V23)]
    out["exact_2"] = msd_from_populations(lindblad_populations(tb_hamiltonian(E[:2], chain[:1]), gamma, t_vals), r[:2])
    out["exact_3"] = msd_from_populations(lindblad_populations(tb_hamiltonian(E[:3], chain[:2]), gamma, t_vals), r[:3])
    out["exact_4chain"] = msd_from_populations(lindblad_populations(tb_hamiltonian(E, chain), gamma, t_vals), r)
    out["exact_4ring"] = msd_from_populations(
        lindblad_populations(tb_hamiltonian(E, chain + [(0, 3, V03_ring)]), gamma, t_vals), r)

    if verbose:
        print(f"gamma = {gamma} THz: kappa01={k01:.4g} kappa12={k12:.4g} kappa23={k23:.4g} kappa03={k03:.4g} ps^-1")
        print(f"  4-chain rates {np.sort(lam_c)}  4-ring rates {np.sort(lam_r)}")
    # checks: analytic rate-equation curves vs matrix exponential
    ts = t_vals[::50]
    sl = slice(None, None, 50)
    check("2-level rate eq. vs expm", out["rate_2"][sl],
          msd_from_populations(rate_populations_expm(rate_matrix(2, [(0, 1, k01)]), ts), r[:2]), 1e-9)
    check("3-level rate eq. vs expm", out["rate_3"][sl],
          msd_from_populations(rate_populations_expm(rate_matrix(3, [(0, 1, k01), (1, 2, k12)]), ts), r[:3]), 1e-9)
    check("4-level chain residues vs expm", out["rate_4chain"][sl],
          msd_from_populations(rate_populations_expm(rate_matrix(4, [(0, 1, k01), (1, 2, k12), (2, 3, k23)]), ts), r), 1e-9)
    check("4-level ring residues vs expm", out["rate_4ring"][sl],
          msd_from_populations(rate_populations_expm(rate_matrix(4, [(0, 1, k01), (1, 2, k12), (2, 3, k23), (0, 3, k03)]), ts), r), 1e-9)
    return out

if __name__ == "__main__":
    import sys
    curves = {g: compute_all_curves(g) for g in GAMMAS}

    # the 4-chain residue solution must equal Nowshin's modal formula (same a, start site 0)
    src = open("nowshin_all.py").read().split("\n# Calculate for gamma")[0]
    src = src.replace("t_vals = np.linspace(0, 200, 1000)", "t_vals = np.arange(0.0, 200.0 + 1e-9, 0.1)")
    ns = {}; exec(src, ns)
    for g in GAMMAS:
        m2, m3, m4 = ns["compute_all_curves"](g)
        check(f"gamma={g:g}: 4-chain residues vs all.py modal", curves[g]["rate_4chain"], m4, 1e-8)

    df = pd.DataFrame({"time_ps": t_vals})
    for g in GAMMAS:
        for k, v in curves[g].items():
            df[f"MSD_{k}_gamma{g:g}_Angstrom2"] = v
    df.to_csv("MSD_models_corrected.csv", index=False, float_format="%.10g")
    print("CSV saved as: MSD_models_corrected.csv")
