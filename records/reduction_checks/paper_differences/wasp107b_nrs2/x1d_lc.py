"""Third opinion from the STScI pipeline's own spectra: MAST x1dints (jwst 3.0.0 box extraction) of one detector,
binned onto our pub grid, light curves fitted the production way (our orbit, production Stage 4 LD fixed, c0 + c1,
production spot window clipped; one 5-sigma residual clip pass), slope against Sing et al. 2024 and against ours.

usage: x1d_lc.py PLANET DET   PLANET w107 | hp1   (x1dints read with python -I from the item's mast_x1dints/)
Writes logs/x1d_<planet>_<det>.log, logs/x1d_lc_<planet>_<det>.npz (t, flux, err), logs/x1d_depths_<planet>_<det>.csv
"""

import glob
import os
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

PLANET, DET = sys.argv[1], sys.argv[2]
PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
if PLANET == "w107":
    sys.path.insert(0, f"{PAPER}/records/reduction_checks/WASP-107b_checks/g395h_slope")
    ITEM = f"{PAPER}/scratch/overnight/w107b_nrs2"
else:
    sys.path.insert(0, f"{PAPER}/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
    ITEM = f"{PAPER}/scratch/overnight/hp1b_nrs2"
import fitlib as fl  # noqa: E402

LOG = f"{ITEM}/logs"
os.makedirs(LOG, exist_ok=True)
out = open(f"{LOG}/x1d_{PLANET}_{DET}.log", "w")


def say(s):
    print(s)
    print(s, file=out, flush=True)


files = sorted(glob.glob(f"{ITEM}/mast_x1dints/*_{DET}_x1dints.fits"))
T, W, F, E = [], [], [], []
for f in files:
    with fits.open(f) as h:
        d = h["EXTRACT1D"].data
        T.append(np.asarray(d["TDB-MID"], float))
        W.append(np.asarray(d["WAVELENGTH"], float))
        F.append(np.asarray(d["FLUX"], float))
        E.append(np.asarray(d["FLUX_ERROR"], float))
        ver = h[0].header.get("CAL_VER"), h[0].header.get("CRDS_CTX")
t = np.concatenate(T) - 2400000.5 if np.concatenate(T)[0] > 2400000 else np.concatenate(T)
wave2, flux2, err2 = np.vstack(W), np.vstack(F), np.vstack(E)
say(f"{PLANET} {DET}: {len(files)} files, {len(t)} integrations, jwst {ver[0]}, {ver[1]}; TDB-MID first {t[0]:.6f}")
wave = np.nanmedian(wave2, axis=0)
say(f"  wavelength varies by at most {np.nanmax(np.nanstd(wave2, axis=0)) * 1e4:.3f} A between integrations")
# fill isolated non-finite pixels from the column's normalized time median
norm = flux2 / np.nanmedian(flux2, axis=0)
bad = ~np.isfinite(flux2)
colmed = np.nanmedian(flux2, axis=0)
flux2 = np.where(bad, np.nanmedian(norm, axis=1)[:, None] * colmed[None, :], flux2)
err2 = np.where(bad, np.nanmedian(err2, axis=0)[None, :], err2)
say(f"  non-finite pixels filled: {bad.sum()} of {bad.size}; columns all non-finite: {np.all(bad, axis=0).sum()}")

if PLANET == "w107":
    lc = fl.load(DET)
    prod = fl.production(DET)
    edges = np.loadtxt(f"{fl.TOP}/{DET}/bins_pub.txt")
    ld = lc["ld_quad"]
    keep = fl.keep_mask(len(lc["t"]))
else:
    lc = fl.load()
    prod = fl.production()
    edges = np.loadtxt(f"{fl.TOP}/nrs2/bins_pub.txt")
    ld = lc["ld_quad"]
    keep = np.ones(len(lc["t"]), bool)
n = min(len(t), len(lc["t"]))
dt = (t[:n] - lc["t"][:n]) * 86400
say(f"  x1dints minus our Stage 4 times: median {np.median(dt):+.2f} s, max |.| {np.max(np.abs(dt)):.2f} s; counts {len(t)} vs {len(lc['t'])}")
assert len(t) == len(lc["t"]) and np.max(np.abs(dt)) < 5, "integrations do not line up with ours"
fb = np.full((len(edges), len(t)), np.nan)
eb = np.full_like(fb, np.nan)
for i, (lo, hi) in enumerate(edges):
    sel = (wave >= lo) & (wave < hi) & np.isfinite(colmed) & (colmed > 0)
    if sel.sum() == 0:
        continue
    fb[i] = flux2[:, sel].sum(1)
    eb[i] = np.sqrt((err2[:, sel] ** 2).sum(1))
np.savez(f"{LOG}/x1d_lc_{PLANET}_{DET}.npz", t=t, flux=fb, err=eb, edges=edges)
L = dict(lc, t=t, flux=fb, err=eb)
d, de = [], []
for ch in range(len(edges)):
    if not np.all(np.isfinite(fb[ch])):
        d.append(np.nan); de.append(np.nan); continue
    k = keep.copy()
    for _ in range(2):
        if PLANET == "w107":
            ft = fl.Fitter(L, ch, ld[ch], fl.OURS[DET], k)
        else:
            ft = fl.Fitter(L, ch, ld[ch], clip=k)
        v = ft.fit()
        full = fl.Fitter(L, ch, ld[ch], fl.OURS[DET], keep) if PLANET == "w107" else fl.Fitter(L, ch, ld[ch])
        r = full.f - full.model(v)
        s = np.std(r)
        good_t = full.t[np.abs(r) < 5 * s]
        k = keep & np.isin(L["t"], good_t)
    d.append(v["rp"] ** 2 * 1e6)
    de.append(2 * v["rp"] * v["rp_err"] * 1e6)
d, de = np.array(d), np.array(de)
say(f"  bins without x1d columns: {np.isnan(d).sum()}")
okb = np.isfinite(d)
w = prod.wave.to_numpy()
pd.DataFrame({"wave": w, "depth": d, "err": de}).to_csv(f"{LOG}/x1d_depths_{PLANET}_{DET}.csv", index=False)
say(f"  x1d depth error / production bar error, median {np.nanmedian(de / prod.e.to_numpy()):.3f}")
if PLANET == "w107":
    dp, ep = fl.reference(DET, prod)
    ours = pd.read_csv(f"{fl.LOGS}/case_base_{DET}.csv").sort_values("ch").d.to_numpy()
    s = fl.bar(w[okb], d[okb], prod.e.to_numpy()[okb], dp[okb], ep[okb])
    say(f"  x1d vs Sing: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), median {s['med_abs']:.3f}")
    s = fl.bar(w[okb], d[okb], prod.e.to_numpy()[okb], ours[okb], prod.e.to_numpy()[okb])
    say(f"  x1d vs ours (lsq base): slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")
else:
    for col in ("EurTD", "FireTD", "TswTD"):
        _, dp, ep = fl.reference("NRS2", col)
        s = fl.bar_slope(w[okb], d[okb], prod.e.to_numpy()[okb], dp[okb], ep[okb])
        say(f"  x1d vs {col}: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")
    ours = pd.read_csv(f"{PAPER}/records/reduction_checks/nirspec_slopes_round2/logs/hp1_depths_prod_base.csv").depth.to_numpy()
    s = fl.bar_slope(w[okb], d[okb], prod.e.to_numpy()[okb], ours[okb], prod.e.to_numpy()[okb])
    say(f"  x1d vs ours (lsq base): slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")
