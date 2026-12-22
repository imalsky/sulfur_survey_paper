"""Depth change of each bin when only the flagged columns are masked, not their neighbours: from the ratio of the two
summed Stage 3 light curves, regressed on the white-light transit shape plus a line. Every detector with a mask."""
import glob, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import h5py, numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"
def job(a):
    t, det, bins = a
    runs = sorted((r for r in glob.glob(f"{P}{t}/{det}/Stage3/S3_*") if glob.glob(r + "/ap*/*SpecData.h5")), key=os.path.getmtime)
    m = json.load(open(runs[-1] + "/STAGE3_COMPLETE"))["masked_columns"]
    with h5py.File(glob.glob(runs[-1] + "/ap*/*SpecData.h5")[0], "r") as h:
        x, w = h["x"][:], h["wave_1d"][:]
        f = np.where(h["optmask"][:].astype(bool), np.nan, h["optspec"][:]).astype(float)
    if f.shape[1] != len(x): f = f.T
    n = max(1, f.shape[0] // 300); k = f.shape[0] // n
    f = np.nanmedian(f[: n * k].reshape(k, n, -1), axis=1)
    med = np.nanmedian(f, 0); f = np.where(np.isfinite(f), f, med)
    core = {c for c in m if (c - 1 in m or c - 1 < x.min()) and (c + 1 in m or c + 1 > x.max())}
    mk, co = np.isin(x, m), np.isin(x, list(core)); lo_b, hi_b = np.loadtxt(bins, unpack=True, ndmin=2)
    inb = (w >= lo_b.min()) & (w < hi_b.max()) & np.logical_not(mk)
    white = f[:, inb].sum(1); depth = json.load(open(f"{P}{t}/orbit.json"))["detectors"][det]["rp"] ** 2
    tt = np.linspace(-1, 1, k); s = k // 12
    sh = 1 - white / np.nanpercentile(white, 85); sh = np.clip(sh / np.nanpercentile(sh, 90), 0, 1); use = np.arange(k) > s
    A = np.stack([np.ones(k), tt, -sh], 1)[use]; out = []
    for lo, hi in zip(lo_b, hi_b):
        i = (w >= lo) & (w < hi)
        if not (i & mk).any() or not (i & mk & np.logical_not(co)).any(): continue
        y = f[:, i & np.logical_not(co)].sum(1) / f[:, i & np.logical_not(mk)].sum(1); y = (y / np.median(y))[use]
        c, *_ = np.linalg.lstsq(A, y, rcond=None); r = y - A @ c; e = np.sqrt((np.linalg.inv(A.T @ A) * r.var())[2, 2])
        out.append((t, det, (lo + hi) / 2, i.sum(), (i & mk).sum(), c[2] * 1e6, e * 1e6))
    return out
if __name__ == "__main__":
    J = [(b.split("/")[-3], b.split("/")[-2], b) for b in sorted(glob.glob(P + "*/*/bins_sci.txt")) if "_inj/" not in b]
    ok = []
    for j in J:
        r = sorted((r for r in glob.glob(f"{P}{j[0]}/{j[1]}/Stage3/S3_*") if glob.glob(r + "/ap*/*SpecData.h5")), key=os.path.getmtime)
        if r and json.load(open(r[-1] + "/STAGE3_COMPLETE")).get("masked_columns"): ok.append(j)
    with ProcessPoolExecutor(4) as ex: R = [q for o in ex.map(job, ok) for q in o]
    D = pd.DataFrame(R, columns="t det wave ncol masked dd e".split())
    E = []
    for (t, det), g in D.groupby(["t", "det"]):
        s = pd.concat([pd.read_csv(f) for f in glob.glob(P + t + "/spectrum/*.csv")]); se = 1e6 * s["rp/rs"] * (s["rp/rs_err_low"] + s["rp/rs_err_hih"])
        E += [(i, float(se.iloc[int(np.argmin(np.abs(s.wave - v)))])) for i, v in g.wave.items()]
    D["err"] = pd.Series(dict(E)); D["sig"] = D.dd / D.err; D.to_csv(W + "nir.csv", index=False)
    print(D.groupby(["t", "det"]).agg(n=("dd", "size"), rms=("dd", "std"), mx=("dd", lambda v: np.abs(v).max()), rms_sig=("sig", "std"), max_sig=("sig", lambda v: np.abs(v).max())).round(2).to_string())
    print(D.reindex(D.sig.abs().sort_values(ascending=False).index).head(20).round(2).to_string())
