"""HD 189733b F322W2 fixed-window arms (process_fix322.py): paired and full-fit depth changes against s_eu_trace, the slope and the step at
3.05 um, with a moving-block bootstrap of the integrations (the same blocks in every bin).

usage: fitfix322.py OUTDIR [NBOOT] [BLOCK]
Inputs: OUTDIR/fix_seg*.npz (14 segments): optimal spectra s_<bg>_<fix|trace>, bg eu or sparta (as coded), window
rows 28-38 fixed (SPARTA optimal_extract.py) or half-height 5 about the trace. Reference s_eu_trace.
Per bin (our Stage 4 pub bins), A_eu is fitted with fitlib322.Fitter (production model, start trim 879, spot window
6500-7201 masked); the paired regression r = f_X/med - f_ref/med on [1, t, exp(-r1 tau), -s(t)] gives Delta.
Statistics over bins with the pass bar's sigma (s1_baseline.csv sigma_bar): slope (fixed weights 1/sigma) and the
step at 3.05 um (weighted mean of bins at or above 3.05 um minus below, weights 1/sigma^2).
Writes OUTDIR/fitfix_bins.csv, fitfix_summary.csv, fitfix_boot.npz.
"""

import glob
import sys

import h5py
import numpy as np
import pandas as pd
import xarray as xr

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope"
sys.path.insert(0, H)
from fitlib322 import SPOT_FU_D, TIME_OFFSET, TOP, TRIM, Fitter, lcfile  # noqa: E402

BREAK = 3.05
VARIANTS = ["s_eu_fix", "s_sparta_fix", "s_sparta_trace"]
REF = "s_eu_trace"


def stats(w, d, sig):
    """Slope (fixed weights 1/sigma) and the step at BREAK (weights 1/sigma^2)."""
    x = w - w.mean()
    slope = np.polyfit(x, d, 1, w=1 / sig)[0]
    hi = w >= BREAK
    wt = 1 / sig**2
    step = np.average(d[hi], weights=wt[hi]) - np.average(d[~hi], weights=wt[~hi])
    return slope, step


def main():
    out = sys.argv[1]
    nboot = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    block = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    files = sorted(glob.glob(f"{out}/fix_seg*.npz"))
    assert len(files) == 14, f"need 14 segments, found {len(files)}"
    segs = [np.load(f) for f in files]
    t = np.concatenate([s["time"] for s in segs]) - TIME_OFFSET
    cat = {k: np.concatenate([s[k] for s in segs], axis=0) for k in [REF] + VARIANTS}
    keys = [REF] + VARIANTS
    s3 = glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/ap9_bg14/*SpecData.h5")[0]
    with h5py.File(s3, "r") as h:
        wave = h["wave_1d"][:]
        tprod = h["time"][:] - TIME_OFFSET
    assert np.allclose(t, tprod, atol=2e-6), "time axis differs from production"
    keep = np.ones(len(t), bool)
    keep[:TRIM] = False
    keep[SPOT_FU_D[0] : SPOT_FU_D[1]] = False
    dd = xr.open_dataset(lcfile("pub"))
    wlo, whi, ldq = dd.wave_low.values, dd.wave_hi.values, dd["exotic-ld_quad"].values
    dd.close()
    base = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    assert np.allclose(base.wave_low.values, wlo)
    sig = base.sigma_bar.values
    wmid = 0.5 * (wlo + whi)
    nancol = np.zeros(len(wave), bool)
    for k in keys:
        nancol |= np.isnan(cat[k]).any(axis=0)
    print("integrations", len(t), "kept", keep.sum(), "columns dropped", int(nancol.sum()), flush=True)
    tk = t[keep]
    per_bin, rows = [], []
    for ib in range(len(wlo)):
        cols = (wave >= wlo[ib]) & (wave < whi[ib]) & ~nancol
        lcs = {k: np.nansum(cat[k][:, cols], axis=1)[keep] for k in keys}
        ok = np.ones(keep.sum(), bool)
        for k in keys:
            med = pd.Series(lcs[k]).rolling(31, center=True, min_periods=5).median().to_numpy()
            r = lcs[k] / med - 1
            ok &= np.isfinite(r) & (np.abs(r) < 5 * 1.4826 * np.nanmedian(np.abs(r)))
        fr = lcs[REF][ok]
        F = Fitter(tk[ok], fr, np.full(ok.sum(), np.std(np.diff(fr)) / np.sqrt(2)), ldq[ib])
        A = F.fit()
        F.p.rp = A["rp"]
        s = (1 - F.m.light_curve(F.p)) / A["rp"] ** 2
        X = np.vstack([np.ones_like(s), F.tl_poly, np.exp(-A["r1"] * F.tl_ramp), -s]).T
        fA = fr / np.median(fr)
        rs = {v: lcs[v][ok] / np.median(lcs[v][ok]) - fA for v in VARIANTS}
        per_bin.append((X, rs, np.flatnonzero(ok)))
        full = {}
        for kk in keys:
            ff = lcs[kk][ok]
            full[kk] = Fitter(tk[ok], ff, np.full(ok.sum(), np.std(np.diff(ff)) / np.sqrt(2)), ldq[ib]).fit()["rp"] ** 2 * 1e6
        row = {"bin": ib, "wave": wmid[ib], "depth_ref_lsq": A["rp"] ** 2 * 1e6, "r1": A["r1"], "ncols": int(cols.sum())}
        for v in VARIANTS:
            coef, *_ = np.linalg.lstsq(X, rs[v], rcond=None)
            row[f"d_{v}"] = coef[3] * 1e6
            row[f"full_{v}"] = full[v] - full[REF]
        row["full_ref"] = full[REF]
        rows.append(row)
        print(ib, round(wmid[ib], 3), {v: round(row[f"d_{v}"], 1) for v in VARIANTS}, flush=True)
    tab = pd.DataFrame(rows)
    tab["sigma_bar"] = sig
    tab.to_csv(f"{out}/fitfix_bins.csv", index=False)
    n = keep.sum()

    def deltas(sel):
        res = {v: np.empty(len(wlo)) for v in VARIANTS}
        for ib, (X, rs, idx) in enumerate(per_bin):
            pos = np.searchsorted(idx, sel)
            k = pos < len(idx)
            k[k] &= idx[pos[k]] == sel[k]
            r_ = pos[k]
            Xb = X[r_]
            XtXi = np.linalg.inv(Xb.T @ Xb)
            for v in VARIANTS:
                res[v][ib] = (XtXi @ (Xb.T @ rs[v][r_]))[3] * 1e6
        return res

    rng = np.random.default_rng(20261222)
    nblk = int(np.ceil(n / block))
    boot = {v: np.empty((nboot, len(wlo))) for v in VARIANTS}
    for b in range(nboot):
        starts = rng.integers(0, n - block + 1, nblk)
        sel = np.sort((starts[:, None] + np.arange(block)[None, :]).ravel()[:n])
        r = deltas(sel)
        for v in VARIANTS:
            boot[v][b] = r[v]
        if (b + 1) % 100 == 0:
            print("replicate", b + 1, flush=True)
    np.savez(f"{out}/fitfix_boot.npz", **boot)
    # references: ours - Zhang and the tabled Fu numbers
    fu = pd.read_csv(f"{H}/logs/s5_fu.csv")
    refs = {
        "ours-Zhang": base.d_emcee.values - base.d_pub.values,
        "Fu-Zhang": fu.d_fu_rebinned.values - fu.d_zhang.values,
        "Fu(uncorr)-Zhang": fu.d_fu_uncorrected.values - fu.d_zhang.values,
        "ours-Fu": base.d_emcee.values - fu.d_fu_rebinned.values,
    }
    summ = []
    for name, d in refs.items():
        sl, st = stats(wmid, d, sig)
        summ.append({"quantity": f"tabled {name}", "slope": sl, "slope_std": np.nan, "step": st, "step_std": np.nan})
    pairs = {v: (tab[f"d_{v}"].values, boot[v]) for v in VARIANTS}
    for a, b_ in (("s_sparta_fix", "s_sparta_trace"), ("s_eu_fix", "s_sparta_fix")):
        pairs[f"{a}-{b_}"] = (tab[f"d_{a}"].values - tab[f"d_{b_}"].values, boot[a] - boot[b_])
    for name, (d, bb) in pairs.items():
        sl, st = stats(wmid, d, sig)
        bs = np.array([stats(wmid, x, sig) for x in bb])
        summ.append({"quantity": f"paired {name}", "slope": sl, "slope_std": bs[:, 0].std(ddof=1),
                     "step": st, "step_std": bs[:, 1].std(ddof=1)})
    for v in VARIANTS:
        sl, st = stats(wmid, tab[f"full_{v}"].values, sig)
        summ.append({"quantity": f"full-fit {v} - {REF}", "slope": sl, "slope_std": np.nan, "step": st, "step_std": np.nan})
    sl, st = stats(wmid, tab["full_ref"].values - base.d_lsq.values, sig)
    summ.append({"quantity": f"control: full-fit {REF} - production lsq", "slope": sl, "slope_std": np.nan, "step": st,
                 "step_std": np.nan})
    sl, st = stats(wmid, tab["full_ref"].values + tab["full_s_sparta_fix"].values - base.d_pub.values, sig)
    summ.append({"quantity": "SPARTA-window arm (s_sparta_fix) minus Zhang", "slope": sl, "slope_std": np.nan, "step": st,
                 "step_std": np.nan})
    S = pd.DataFrame(summ)
    S.to_csv(f"{out}/fitfix_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(S.round(2).to_string())


if __name__ == "__main__":
    main()
