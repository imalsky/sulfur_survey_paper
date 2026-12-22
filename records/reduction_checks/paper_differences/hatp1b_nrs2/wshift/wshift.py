"""Wavelength-offset test, HAT-P-1b NRS2. Our production Stage 3 optimal spectra binned onto the published grid
shifted by DELTA columns (edges moved by DELTA x local dispersion), least-squares depths with production LD, then the
published Eureka! column minus each: bar slope and the step at 4.65 um. A wavelength offset in their solution would
show as one DELTA that removes their slope and step against ours.
usage: wshift.py NPROC
"""
import glob
import os
import re
import sys
from multiprocessing import Pool

import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

S3 = glob.glob(f"{fl.TOP}/nrs2/Stage3/S3_*/ap4_bg8/S3_*_SpecData.h5")[0]
EDGES = np.loadtxt(f"{fl.TOP}/nrs2/bins_pub.txt")
ECF = open(glob.glob(f"{fl.TOP}/ecf/nrs2/s4_pub/*.ecf")[0]).read()
MASKED = {int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ECF, re.M).group(1))}
BASE = fl.load("nrs2")
h = h5py.File(S3, "r")
WAVE, X = h["wave_1d"][:], h["x"][:].astype(int)
SP, VAR, BAD = h["optspec"][:], h["opterr"][:] ** 2, h["optmask"][:].astype(bool)
h.close()
BAD = BAD | np.logical_not(np.isfinite(SP))
GOOD = np.logical_not(BAD)
COLOK = np.array([c not in MASKED for c in X])
DISP = np.gradient(WAVE)


def binned(delta):
    flux = np.full((len(EDGES), SP.shape[0]), np.nan)
    err = np.full_like(flux, np.nan)
    for i, (lo, hi) in enumerate(EDGES):
        dl = delta * np.interp(0.5 * (lo + hi), WAVE, DISP)
        sel = (WAVE >= lo + dl) & (WAVE < hi + dl) & COLOK
        g = sel[None, :] & GOOD
        n_exp, n_ok = sel.sum(), g.sum(1)
        flux[i] = np.where(g, SP, 0).sum(1) * n_exp / np.maximum(n_ok, 1)
        err[i] = np.sqrt(np.where(g, VAR, 0).sum(1)) * n_exp / np.maximum(n_ok, 1)
    return dict(BASE, flux=flux, err=err)


def run(delta):
    lc = binned(delta)
    d, e = [], []
    for ch in range(len(EDGES)):
        v = fl.Fitter(lc, ch, BASE["ld_quad"][ch]).fit()
        d.append(v["rp"] ** 2 * 1e6)
        e.append(2 * v["rp"] * v["rp_err"] * 1e6)
    return delta, np.array(d), np.array(e)


def step(y, w):
    up = w > 4.65
    return y[up].mean() - y[np.logical_not(up)].mean()


if __name__ == "__main__":
    deltas = [-4, -3, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2, 3, 4]
    with Pool(int(sys.argv[1])) as p:
        res = p.map(run, deltas)
    W = EDGES.mean(1)
    wE, dE, eE = fl.reference("NRS2", "EurTD")
    wT, dT, eT = fl.reference("NRS2", "TswTD")
    print("max |wE-W|", np.abs(wE - W).max(), "max |wT-W|", np.abs(wT - W).max())
    d0 = dict((r[0], r[1]) for r in res)[0]
    lines = ["delta_col | Eur-ours: bar slope, nsig, step, rms | Tsw-ours: slope, step | ours(d)-ours(0): slope, step"]
    rows = []
    for delta, d, e in res:
        bE, bT = fl.bar_slope(W, dE, eE, d, e), fl.bar_slope(W, dT, eT, d, e)
        yE, yT, y0 = dE - d, dT - d, d - d0
        s0 = np.polyfit(W - W.mean(), y0, 1)[0]
        rmsE = np.std(yE - np.polyval(np.polyfit(W, yE, 1), W))
        lines.append(f"{delta:+5.1f} | {bE['slope']:+7.1f} {bE['n_sigma']:5.2f} {step(yE, W):+7.1f} {rmsE:6.1f}"
                     f" | {bT['slope']:+7.1f} {step(yT, W):+7.1f} | {s0:+7.1f} {step(y0, W):+7.1f}")
        rows.append(np.column_stack([np.full(len(W), delta), W, d, e]))
    out = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/wshift"
    np.savetxt(out + "/wshift_depths.csv.tmp", np.vstack(rows), delimiter=",", header="delta_col,wave,depth_ppm,err_ppm")
    os.replace(out + "/wshift_depths.csv.tmp", out + "/wshift_depths.csv")
    with open(out + "/wshift.log.tmp", "w") as f:
        f.write("\n".join(lines) + "\n")
    os.replace(out + "/wshift.log.tmp", out + "/wshift.log")
    print("\n".join(lines))
