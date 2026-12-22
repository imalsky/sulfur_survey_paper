"""F444W copy (outbg of scratch/nircam_miri_diffs/item1, trim CLIP, no spot window). Mechanism check of the row step: the transit signal of the row offset in the box (rowoff_box).

usage: rowoff_check.py   (reads out/seg*.npz, out/fit322_bins.csv)
Per bin: L = sum over the bin's columns of rowoff_box (the row 1/f level inside the box), F = eu flux. The regression
of L/median(F) on [1, t, exp(-r1 tau), -s] gives the transit-shaped part of L in units of the star's depth signal.
A level that does not transit predicts a depth change -depth * L / F from subtracting it; a level that transits
like the star predicts none. The measured change is rowonly - raw from fit322.py.
"""
import glob
import sys

import h5py
import numpy as np
import pandas as pd
import xarray as xr

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f444w_slope"
sys.path.insert(0, H)
from fitlib import CLIP as TRIM, TIME_OFFSET, TOP, Fitter, lcfile  # noqa: E402

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
segs = [np.load(f) for f in sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg/seg*.npz"))]
t = np.concatenate([s["time"] for s in segs]) - TIME_OFFSET
L = np.concatenate([s["rowoff_box"] for s in segs])
Fe = np.concatenate([s["eu"] for s in segs])
with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5")[0], "r") as h:
    wave = h["wave_1d"][:]
keep = np.ones(len(t), bool)
keep[:TRIM] = False
d = xr.open_dataset(lcfile("pub"))
wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
tab = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg/fit_bg_bins.csv")
good = np.isfinite(L).all(0) & np.isfinite(Fe).all(0)
for ib in range(len(wlo)):
    c = (wave >= wlo[ib]) & (wave < whi[ib]) & good
    f = Fe[keep][:, c].sum(1)
    lv = L[keep][:, c].sum(1)
    F = Fitter(t[keep], f, np.full(len(f), np.std(np.diff(f)) / np.sqrt(2)), ldq[ib])
    A = F.fit()
    F.p.rp = A["rp"]
    s = (1 - F.m.light_curve(F.p)) / A["rp"] ** 2
    X = np.vstack([np.ones_like(s), F.tl_poly, np.exp(-A["r1"] * F.tl_ramp), -s]).T
    co, *_ = np.linalg.lstsq(X, lv / np.median(f), rcond=None)
    dep = A["rp"] ** 2
    print(f"{wlo[ib]:.3f} L/F {np.median(lv) / np.median(f) * 1e6:9.1f} ppm; transit part of L/F {co[3] * 1e6:7.2f} ppm"
          f" (star depth {dep * 1e6:.0f}); nontransiting prediction {-dep * np.median(lv) / np.median(f) * 1e6:6.1f};"
          f" measured row_eu (row step on eu) {tab.dpair_row_eu[ib]:6.1f}", flush=True)
