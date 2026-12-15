#!/usr/bin/env python
import ast
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import site_map  # noqa: E402  PDB heme <-> site label

HERE = Path(__file__).resolve().parent
REPO = next(p for p in HERE.parents if (p / "Post-processing_DFT").is_dir())  # repository root
RESULTS = HERE / "results"
PROPAGATION = REPO / "Lindblad_Dynamics" / "RZB_model"   # <protein>/single_run.py holds the parameters used

ES_DIR = HERE / "run_summaries"
HARTREE_MEV = 27211.4
EIG = re.compile(r"eigenvalue=\s*([-+0-9.]+)D([-+]\d+)")


def eigenvalues(summary):
    out = []
    with open(summary, errors="replace") as f:
        for line in f:
            m = EIG.search(line)
            if m:
                out.append(float(m.group(1)) * 10 ** int(m.group(2)))
    return out


def site_eps(summary):
    return eigenvalues(summary)[4]


def coupling_meV(summary): # As defined in Dr. Luke Nambi Mohanam's 2025 paper!
    e = eigenvalues(summary)
    plus, minus, up, down = e[6], e[7], e[8], e[9]
    return 0.5 * math.sqrt((minus - plus) ** 2 - (up - down) ** 2) * HARTREE_MEV


def strip(label):
    return label.rstrip("'\u2032")


def used_parameters(protein):
    """Parameter dictionary `<protein> = {...}` as written in <protein>/single_run.py."""
    tree = ast.parse((PROPAGATION / protein / "single_run.py").read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == protein:
            return ast.literal_eval(node.value)
    raise KeyError(protein)


def used_coupling(par, a, b, n_sites):
    """Coupling between sites a and b (unprimed integers) in the single_run.py layout:
    couplings[0][i] = V(i+1, i+2), couplings[1][i] = V(i+1, i+3), interchain = V(n, 1')."""
    lo, hi = sorted((a, b))
    if (lo, hi) == (1, n_sites):
        return par["interchain"]
    return par["couplings"][hi - lo - 1][lo - 1]


def main():
    site_of = site_map.SITES # protein -> pdb heme -> site label

    out = RESULTS
    out.mkdir(parents=True, exist_ok=True)
    site_rows, pair_rows = [], []
    for prot in sorted(site_of):
        eps = defaultdict(list)
        for d in sorted((ES_DIR / prot / "sites").iterdir()):
            eps[strip(site_of[prot][d.name])].append((d.name, site_eps(d / "summary.txt")))
        avg = {s: sum(v for _, v in lst) / len(lst) for s, lst in eps.items()}
        mean = sum(avg.values()) / len(avg)
        for s in sorted(avg, key=int):
            site_rows.append([prot, s, "+".join(h for h, _ in eps[s]),
                              f"{(avg[s] - mean) * HARTREE_MEV:.3f}"])
        for d in sorted((ES_DIR / prot / "pairs").iterdir()):
            a, b = d.name.split("+")
            sa, sb = site_of[prot][a], site_of[prot][b]
            pair_rows.append([prot, sa, sb, d.name, f"{coupling_meV(d / 'summary.txt'):.3f}"])

    with open(out / "site_energies.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "site", "pdb_hemes_averaged", "site_energy_meV_rel_to_repeat_mean"])
        w.writerows(site_rows)
    with open(out / "couplings.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "site_a", "site_b", "pdb_pair", "coupling_meV"])
        w.writerows(pair_rows)

    # comparison with the parameters used in the propagation (for sanity)
    used = {prot: used_parameters(prot) for prot in site_of}
    worst = 0.0
    print(f"{'protein':7s} {'quantity':22s} {'computed':>9s} {'used':>8s}")
    for prot, s, hemes, val in site_rows:
        ref = used[prot]["energies"][int(s) - 1]
        worst = max(worst, abs(float(val) - ref))
        print(f"{prot:7s} {'e_' + s + ' (' + hemes + ')':22s} {float(val):9.3f} {ref:8.2f}")
    for prot, sa, sb, name, val in pair_rows:
        n = len(used[prot]["energies"])
        ref = used_coupling(used[prot], int(strip(sa)), int(strip(sb)), n)
        worst = max(worst, abs(float(val) - ref))
        print(f"{prot:7s} {'V_' + sa + ',' + sb + ' (' + name + ')':22s} {float(val):9.3f} {ref:8.2f}")
    print(f"largest |computed - used| = {worst:.4f} meV (parameters are rounded to 0.01 meV)")
    if worst > 0.006:
        sys.exit("mismatch with the parameters in Lindblad_Dynamics/RZB_model/*/single_run.py")


if __name__ == "__main__":
    main()
