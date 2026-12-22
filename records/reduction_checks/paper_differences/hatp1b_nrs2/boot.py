"""Paired shift between two light-curve sets of the same integrations and bins (A minus B), with a moving-block
bootstrap of integrations (the same resampled blocks in every channel and both sets).

Statistic per draw: least-squares depths of every channel for A and B (fixed LD from each set's own Stage 4 file,
our orbit, c0 + c1), then slope (ppm/um) of A - B against wavelength and the step at STEP_UM (mean above minus mean
below). Reports the full-data values and the bootstrap standard deviation.

usage: boot.py PLANET LABEL A_LCFILE B_LCFILE [NBOOT] [BLOCK] [NPROC]
  PLANET hp1 | w107 ; A/B either a Stage 4 LCData.h5 or 'binned:<SpecData.h5>:<box|opt>' (binned onto the pub grid
  with the production column mask, production Stage 4 LD).  Writes logs/boot_<LABEL>.csv (one row per draw, row 0 the
  full data) and appends a summary line to logs/boot_summary.log.
"""

import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

PLANET, LABEL, AF, BF = sys.argv[1:5]
NBOOT = int(sys.argv[5]) if len(sys.argv) > 5 else 100
BLOCK = int(sys.argv[6]) if len(sys.argv) > 6 else 40
NPROC = int(sys.argv[7]) if len(sys.argv) > 7 else 4
SEED = 20261221

if PLANET == "hp1":
    sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
    import fitlib as fl  # noqa: E402

    OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/logs"
    STEP_UM = 4.65
    DET = "nrs2"
    PROD_LC = fl.lcfile()
else:
    sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
    import fitlib as fl  # noqa: E402

    OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/logs"
    STEP_UM = 4.5
    DET = os.environ.get("W107_DET", "nrs2")
    PROD_LC = fl.lcfile(DET)


def load_any(spec):
    """Light curves: dict t, flux, err (nch, nint), ld (nch, 2), extra keys for the WASP-107b fitter."""
    import xarray as xr

    if spec.startswith("binned:"):
        import glob
        import re

        import h5py

        _, path, kind = spec.split(":")
        base = load_any(PROD_LC)
        top = fl.TOP
        edges = np.loadtxt(f"{top}/{DET}/bins_pub.txt")
        ecf = open(glob.glob(f"{top}/ecf/{DET}/s4_pub/*.ecf")[0]).read()
        masked = {int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ecf, re.M).group(1))}
        h = h5py.File(path, "r")
        wave, x = h["wave_1d"][:], h["x"][:].astype(int)
        if kind == "box":
            sp, var, bad = h["stdspec"][:], h["stdvar"][:], None
        else:
            sp, var, bad = h["optspec"][:], h["opterr"][:] ** 2, h["optmask"][:].astype(bool)
        h.close()
        bad = ~np.isfinite(sp) if bad is None else (bad | ~np.isfinite(sp))
        colok = np.array([c not in masked for c in x])
        flux = np.full((len(edges), sp.shape[0]), np.nan)
        err = np.full_like(flux, np.nan)
        for i, (lo, hi) in enumerate(edges):
            sel = (wave >= lo) & (wave < hi) & colok
            g = sel[None, :] & ~bad
            n_exp = sel.sum()
            n_ok = g.sum(1)
            f = np.where(g, sp, 0).sum(1) * n_exp / np.maximum(n_ok, 1)  # rescale for flagged pixels
            flux[i] = f
            err[i] = np.sqrt(np.where(g, var, 0).sum(1)) * n_exp / np.maximum(n_ok, 1)
        return dict(base, flux=flux, err=err)
    d = xr.open_dataset(spec)
    flux, err = d.data.values.copy(), d.err.values.copy()
    flux[d.mask.values] = np.nan
    err[d.mask.values] = np.nan
    out = {"t": d.time.values.copy(), "flux": flux, "err": err, "ld": d["exotic-ld_quad"].values.copy(),
           "wave": 0.5 * (d.wave_low.values + d.wave_hi.values)}
    if PLANET == "w107":
        out.update(y=d.centroid_y.values.copy(), sy=d.centroid_sy.values.copy())
    d.close()
    return out


A, B = load_any(AF), load_any(BF)
assert np.allclose(A["t"], B["t"]) and A["flux"].shape == B["flux"].shape
W = A["wave"]
NINT = len(A["t"])
KEEP = np.ones(NINT, bool) if PLANET == "hp1" else fl.keep_mask(NINT)


FREE_A = os.environ.get("FREE_A") == "1"  # set A fitted with the limb darkening free per channel (q or u in 0-1)


def depths(L, idx, free=False):
    sub = {k: (v[..., idx] if k in ("flux", "err") else v[idx] if k in ("t", "y", "sy") else v) for k, v in L.items()}
    d = []
    for ch in range(L["flux"].shape[0]):
        if PLANET == "hp1":
            v = fl.Fitter(sub, ch, L["ld"][ch]).fit(free_u=free)
        else:
            v = fl.Fitter(sub, ch, L["ld"][ch], fl.OURS[DET], KEEP[idx]).fit(free_q=free)
        d.append(v["rp"] ** 2 * 1e6)
    return np.array(d)


def stats(dA, dB):
    y = dA - dB
    slope = np.polyfit(W - W.mean(), y, 1)[0]
    hi = W > STEP_UM
    return slope, y[hi].mean() - y[~hi].mean(), y.mean()


def draw(k):
    if k == 0:
        idx = np.arange(NINT)
    else:
        rng = np.random.default_rng(SEED + k)
        nb = int(np.ceil(NINT / BLOCK))
        starts = rng.integers(0, NINT - BLOCK + 1, nb)
        idx = np.sort(np.concatenate([np.arange(s, s + BLOCK) for s in starts])[:NINT])
    dA, dB = depths(A, idx, FREE_A), depths(B, idx)
    return (k, *stats(dA, dB))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    with Pool(NPROC) as p:
        res = p.map(draw, range(NBOOT + 1))
    df = pd.DataFrame(res, columns=["draw", "slope", "step", "mean"]).sort_values("draw")
    tmp = f"{OUT}/boot_{LABEL}.csv.tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, f"{OUT}/boot_{LABEL}.csv")
    b = df[df.draw > 0]
    line = (f"{LABEL} ({PLANET} {DET}): A-B slope {df.slope.iloc[0]:+.1f} +- {b.slope.std():.1f} ppm/um (block bootstrap, "
            f"{len(b)} draws, block {BLOCK}), step at {STEP_UM} um {df.step.iloc[0]:+.1f} +- {b.step.std():.1f} ppm, "
            f"mean {df['mean'].iloc[0]:+.1f} +- {b['mean'].std():.1f}")
    print(line)
    with open(f"{OUT}/boot_summary.log", "a") as f:
        f.write(line + f"   [A {AF}; B {BF}]\n")
