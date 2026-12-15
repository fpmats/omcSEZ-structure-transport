#!/usr/bin/env python
import argparse
import os
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from heme_runs import RUNS, ALT_RUNS, REPO

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

SIGMA = 10.0 # cm^-1, rms Gaussian width used for the published spectra
GRID = np.arange(0.0, 3800.0 + 0.25, 0.5)
# mkspec's Raman output depends on the lower end of the requested interval, so always use
# the interval of the original ramspec.dat files (-100..3800 cm^-1) and crop afterwards.
MK_LO, MK_HI = -100.0, 3800.0
STICK_SIGMA = 0.02    # cm^-1, linewidth for the "stick" mkspec run
STICK_RES = 0.001

_num = re.compile(r"^-?\d+(\.\d*)?([eEdD][-+]?\d+)?$")


# parsing
def read_vibspectrum(path):
    """Return DataFrame(mode, freq, ir_kmmol) from a TURBOMOLE vibspectrum file.
    Translational/rotational rows have no symmetry label, so the frequency column is found
    as the first numeric entry after the mode number."""
    rows = []
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "$")):
            continue
        t = s.split()
        nums = [x for x in t[1:] if _num.match(x)]
        rows.append((int(t[0]), float(nums[0]), float(nums[1])))
    return pd.DataFrame(rows, columns=["mode", "freq", "ir_kmmol"])


def read_raman_block(control):
    """Parse the `$raman spectrum` block that `intense` writes to control."""
    txt = Path(control).read_text()
    block = txt.split("$raman spectrum", 1)[1].split("\n$", 1)[0]
    rows = []
    for line in block.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        t = [x.replace("D", "e") for x in s.split()]
        # mode [sym] freq sel a' gamma' TT II  -> last six tokens are fixed
        rows.append((int(t[0]), float(t[-6]), float(t[-4]), float(t[-3]),
                     float(t[-2]), float(t[-1])))
    return pd.DataFrame(rows, columns=["mode", "freq_raman", "dalpha_iso", "dgamma",
                                       "raman_TT", "raman_IIII"])


def gaussian_broaden(x, freqs, weights, sigma=SIGMA):
    """Sum of unit-height Gaussians exp(-(x-f)^2 / 2 sigma^2) (mkspec convention),
    normalised to max = 1. Only real (f > 0) modes contribute."""
    m = freqs > 0
    f, w = freqs[m], weights[m]
    y = np.zeros_like(x)
    for i in range(0, len(f), 64):
        y += (w[i:i + 64][None, :] *
              np.exp(-(x[:, None] - f[i:i + 64][None, :]) ** 2 / (2 * sigma ** 2))).sum(1)
    return y / y.max() if y.max() > 0 else y


# mkspec
def _mkspec_raman(rundir, workdir, out, lo, hi, res, width):
    """Run mkspec (Raman, (unpol,unpol), Gaussian, relative intensity) on copies of the
    files from `rundir`. Answers follow the interactive prompts of TURBOMOLE 7.7.1."""
    for f in ("control", "vibspectrum", "coord", "basis", "auxbasis"):
        if (rundir / f).exists():
            shutil.copy(rundir / f, workdir / f)
    answers = "\n".join([
        "4",                 # vibrational Raman spectrum
        out,                 # output file name
        "1",                 # (unpol,unpol)
        "rcm",               # cm^-1
        f"{lo},{hi}",        # interval
        f"{res}",            # resolution
        "1",                 # Gaussian
        f"{width}",          # rms line width
        "0",                 # offset
        "1",                 # scaling factor
        "4",                 # relative intensity
        "1",                 # linear y
        "", "", "", ""]) + "\n"
    r = subprocess.run(["mkspec"], input=answers, text=True, cwd=workdir,
                       capture_output=True, timeout=1800)
    if "all done" not in (r.stdout + r.stderr):
        raise RuntimeError(f"mkspec failed in copy of {rundir}:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return pd.read_csv(workdir / out, sep=r"\s+", comment="#", header=None,
                       names=["x", "y"], engine="c").to_numpy()


def _read_dat(path, every=1):
    a = pd.read_csv(path, sep=r"\s+", comment="#", header=None, names=["x", "y"],
                    engine="c").to_numpy()
    return a[::every]


# doing it all per heme
def process(key_run):
    (prot, heme), rundir = key_run
    rundir = Path(rundir)
    tag = f"{prot}_{heme}"
    ir = read_vibspectrum(rundir / "vibspectrum")
    ram = read_raman_block(rundir / "control")
    if len(ir) != len(ram) or not np.allclose(ir.freq, ram.freq_raman, atol=0.011):
        raise ValueError(f"{tag}: vibspectrum and $raman spectrum modes do not line up")
    modes = ir.merge(ram, on="mode")

    with tempfile.TemporaryDirectory(prefix=f"mkspec_{tag}_") as td:
        td = Path(td)
        ram_broad = _mkspec_raman(rundir, td, "ram_broad.dat", MK_LO, MK_HI, 0.5, SIGMA)
        stick = _mkspec_raman(rundir, td, "ram_stick.dat", MK_LO, MK_HI,
                              STICK_RES, STICK_SIGMA)

    # stick height = max of the narrow-line spectrum within +-5*sigma of each mode
    xs, ys = stick[:, 0], stick[:, 1]
    h = np.zeros(len(modes))
    for i, f in enumerate(modes.freq.to_numpy()):
        if f <= 0:
            continue
        lo, hi = np.searchsorted(xs, [f - 5 * STICK_SIGMA, f + 5 * STICK_SIGMA])
        h[i] = ys[lo:hi].max() if hi > lo else 0.0
    # near-degenerate modes (< ~0.1 cm^-1 apart) share one peak; give it to one of them (for visual clarity later)
    fr = modes.freq.to_numpy()
    order = np.argsort(fr)
    for a, b in zip(order[:-1], order[1:]):
        if fr[a] > 0 and fr[b] - fr[a] < 5 * STICK_SIGMA:
            h[a] = 0.0
    modes["raman_unpol_rel"] = h / h.max()
    modes["ir_rel"] = modes.ir_kmmol / modes.ir_kmmol[modes.freq > 0].max()
    modes.loc[modes.freq <= 0, ["ir_rel", "raman_unpol_rel"]] = 0.0

    ir_curve = gaussian_broaden(GRID, modes.freq.to_numpy(), modes.ir_kmmol.to_numpy())
    raman_curve = np.interp(GRID, ram_broad[:, 0], ram_broad[:, 1])
    raman_curve /= raman_curve.max()

    # validation (between numpy and mkspec)
    val = {}
    rebroad = gaussian_broaden(GRID, modes.freq.to_numpy(), h)
    val["raman_sticks_vs_mkspec_curve_maxdiff"] = float(np.abs(rebroad - raman_curve).max())
    for name, curve in (("vibspec.dat", ir_curve), ("ramspec.dat", raman_curve)):
        p = rundir / name
        if p.exists():
            ref = _read_dat(p, every=500)          # original grid: -100..3800 step 0.001
            ref = ref[ref[:, 0] >= GRID[0]]        # compare on the plotted range only
            val[f"{name}_maxdiff"] = float(np.abs(np.interp(ref[:, 0], GRID, curve,
                                                            left=0, right=0) - ref[:, 1]).max())
        else:
            val[f"{name}_maxdiff"] = np.nan

    DATA.mkdir(exist_ok=True)
    modes.to_csv(DATA / f"{tag}_modes.csv", index=False, float_format="%.6g")
    pd.DataFrame({"wavenumber_cm-1": GRID, "IR_rel": ir_curve,
                  "Raman_rel": raman_curve}).to_csv(DATA / f"{tag}_spectra.csv",
                                                    index=False, float_format="%.6g")
    imag = modes.freq[modes.freq < 0].to_numpy()
    return {"protein": prot, "heme": heme, "n_modes": int((modes.freq != 0).sum()),
            "n_imaginary": len(imag),
            "imaginary_cm-1": " ".join(f"{abs(v):.2f}i" for v in sorted(imag)),
            "lowest_real_cm-1": float(modes.freq[modes.freq > 0].min()),
            "highest_cm-1": float(modes.freq.max()),
            **val, "run_dir": "<repo>/" + rundir.relative_to(REPO).as_posix()}


def main():
    ap = argparse.ArgumentParser(description='Extract IR and Raman data for every single-heme Fe(III) TURBOMOLE 7.7.1 calculation and write tidy CSV files used by plot_vibrational_spectra.py.')
    ap.add_argument("--include-alt", action="store_true",
                    help="also process OmcS 503A/504A noCOO_avoid_vdW_contact runs")
    ap.add_argument("--nproc", type=int, default=int(os.environ.get("NSLOTS", 4)))
    args = ap.parse_args()
    if shutil.which("mkspec") is None:
        raise SystemExit("mkspec not found: load turbomole/7.7.1 first (see run_all.sh)")
    runs = dict(RUNS)
    if args.include_alt:
        runs.update(ALT_RUNS)
    with ProcessPoolExecutor(max_workers=args.nproc) as ex:
        rows = list(ex.map(process, runs.items()))
    df = pd.DataFrame(rows).sort_values(["protein", "heme"])
    df.to_csv(DATA / "summary.csv", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(df.drop(columns="run_dir").to_string(index=False))


if __name__ == "__main__":
    main()
