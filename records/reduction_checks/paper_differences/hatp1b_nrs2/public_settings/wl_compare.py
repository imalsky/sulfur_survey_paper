"""Published Fig. 1 white light curve (vector extraction, r8/wlc_fig_<det>.csv) against our white light curves.

Both curves: same matched integrations, same model (batman quadratic, our orbit for the detector, production white
LD fixed, c0 + c1 t), free rp. Reports fig minus candidate white depth (ppm) with a paired moving-block bootstrap
(same blocks for both, BLOCK integrations), and the Pearson correlation of the two residual series.

usage: wl_compare.py DET NBOOT BLOCK NAME=LCDATA [NAME=LCDATA ...]   (DET nrs1|nrs2; LCDATA a Stage 4 LCData.h5)
Optional env CUT="i0:i1" drops matched integrations i0..i1-1 (index in the figure series).
Appends to r9/wl_compare_<det>.log and writes r9/wl_ratio_<det>_<NAME>.csv (binned fig/candidate ratio).
"""
import os
import sys

import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2"
DET, NBOOT, BLOCK = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
CANDS = [a.split("=", 1) for a in sys.argv[4:]]
ORB = fl.OURS_NRS2 if DET == "nrs2" else fl.OURS_NRS1
fig = np.genfromtxt(f"{HERE}/r8/wlc_fig_{DET}.csv", delimiter=",", names=True)
tf, ff = fig["mjd_minus_60632"] + 60632.0, fig["flux"]
with h5py.File(fl.lcfile(DET)) as h:
    U = np.array(h["exotic-ld_quad_white"][0])


def white(path):
    with h5py.File(path) as h:
        t = np.array(h["time"])
        f = np.array(h["flux_white"])
        m = np.array(h["mask_white"]).astype(bool)
    f[m] = np.nan
    return t, f


def fit(t, f):
    lc = {"t": t, "flux": f[None, :], "err": np.full((1, len(t)), 2e-4)}
    F = fl.Fitter(lc, 0, U, orbit=ORB)
    v = F.fit()
    model = np.full(len(t), np.nan)
    good = np.isfinite(f)
    model[good] = F.model(v) * np.nanmedian(f)
    return v["rp"] ** 2 * 1e6, model


def match(t):
    j = np.searchsorted(t, tf)
    j = np.clip(j, 1, len(t) - 1)
    j = np.where(np.abs(t[j - 1] - tf) < np.abs(t[j] - tf), j - 1, j)
    ok = np.abs(t[j] - tf) < 3e-5
    return j, ok


log = open(f"{HERE}/r9/wl_compare_{DET}.log", "a")
cut = os.environ.get("CUT")
rng = np.random.default_rng(20261222)
for name, path in CANDS:
    t, f = white(path)
    j, ok = match(t)
    keep = ok & np.isfinite(f[j]) & np.isfinite(ff)
    if cut:
        a, b = (int(x) for x in cut.split(":"))
        keep[a:b] = False
    idx = np.flatnonzero(keep)
    T, A, B = tf[idx], ff[idx], f[j[idx]]
    dA, mA = fit(T, A)
    dB, mB = fit(T, B)
    rA, rB = A / mA - 1, B / mB - 1
    corr = np.corrcoef(rA, rB)[0, 1]
    n = len(T)
    nb = int(np.ceil(n / BLOCK))
    diffs = []
    for _ in range(NBOOT):
        st = rng.integers(0, n - BLOCK + 1, nb)
        s = np.sort(np.concatenate([np.arange(k, k + BLOCK) for k in st])[:n])
        diffs.append(fit(T[s], A[s])[0] - fit(T[s], B[s])[0])
    err = np.std(diffs) if NBOOT > 1 else np.nan
    # binned ratio, normalised by the out-of-transit (|t - t0| > 0.07 d) linear trend
    R = (A / B)
    oot = np.abs(T - ORB["t0"]) > 0.07
    c = np.polyfit(T[oot] - T.mean(), R[oot], 1)
    Rn = R / np.polyval(c, T - T.mean()) - 1
    # expected ratio shape for a pure depth difference: model_A/model_B normalised the same way
    S = (mA / mB)
    cS = np.polyfit(T[oot] - T.mean(), S[oot], 1)
    Sn = S / np.polyval(cS, T - T.mean()) - 1
    bins = np.arange(0, n, 20)
    with open(f"{HERE}/r9/wl_ratio_{DET}_{name}.csv", "w") as o:
        o.write("t_mid,ratio_ppm,ratio_err_ppm,depthdiff_shape_ppm,n\n")
        for b0 in bins:
            s = slice(b0, min(b0 + 20, n))
            x = Rn[s]
            o.write(f"{T[s].mean() - 60632:.5f},{x.mean() * 1e6:.1f},{x.std(ddof=1) / np.sqrt(len(x)) * 1e6:.1f},{Sn[s].mean() * 1e6:.1f},{len(x)}\n")
    chi_shape = np.sum(((Rn - Sn) / np.std(Rn[oot])) ** 2) / n
    line = (f"{DET} {name}{' CUT=' + cut if cut else ''}: n={n} fig depth {dA:.1f} cand depth {dB:.1f} "
            f"fig-cand {dA - dB:+.1f} +- {err:.1f} ppm (paired block bootstrap {NBOOT}x{BLOCK}); "
            f"residual corr {corr:.3f}; ratio-minus-depth-shape chi2/n {chi_shape:.2f}  [{path}]")
    print(line, flush=True)
    log.write(line + "\n")
    log.flush()
