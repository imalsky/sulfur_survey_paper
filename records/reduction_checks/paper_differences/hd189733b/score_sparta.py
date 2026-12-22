"""Score the end-to-end SPARTA run (sparta_run/work/p2/data.pkl) on HD 189733b F322W2 against Zhang et al. 2025.

Light curves: SPARTA's per-integration optimal spectra after gather_and_filter.py (its row rejection and pixel
cleaning), summed over Zhang's 50 nm bins on SPARTA's own wavelength solution (wave >= lo and < hi, as
algorithms.get_data_pickle). Two fits, each also applied to our production light curves as the control:
  ours:  fitlib322.Fitter, production model, production orbit and limb darkening, trim 879, spot window 6500-7201.
  zhang: their stated recipe (Test 7 "Zhang all" plus their x, y terms): additive eq. 1 with cx x + cy y, a/R* 8.884,
         b 0.66655, Stagger u1 fixed and u2 free, their spot phases, trim 879.
Metrics against Zhang's table: slope (weights 1/sigma_bar), step at 3.05 um, rms of the difference about its mean,
median error ratio (ours / Zhang), mean offset. Writes sparta_run/score.csv and score_bins.csv.
usage: score_sparta.py [PKL] [TAG] [NWORK]
"""
import glob
import pickle
import sys
from multiprocessing import get_context

import numpy as np
import pandas as pd
import xarray as xr

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope"
O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
sys.path.insert(0, H)
sys.path.insert(0, O)
from fitlib322 import ORBIT, PER, SPOT_FU_D, TIME_OFFSET, TRIM, Fitter, lcfile, load  # noqa: E402
from fit322 import stats  # noqa: E402

PKL = sys.argv[1] if len(sys.argv) > 1 else f"{O}/sparta_run/work/p2/data.pkl"
TAG = sys.argv[2] if len(sys.argv) > 2 else "sparta"
NWORK = int(sys.argv[3]) if len(sys.argv) > 3 else 6
A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
ORB_Z = {"t0": ORBIT["t0"], "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}
WIN_Z = (ORBIT["t0"] - 0.000519 * PER, ORBIT["t0"] + 0.00695 * PER)


def one(a):
    t, f, u_ours, u_stag, x, y, recipe = a
    e = np.full(len(f), np.std(np.diff(f)) / np.sqrt(2))
    if recipe == "ours":
        v = Fitter(t, f, e, u_ours).fit()
    else:
        v = Fitter(t, f, e, u_stag, orbit=ORB_Z, additive=True, xpos=x if np.std(x) > 0 else None, ypos=y).fit(fit_u2=True)
    return v["rp"] ** 2 * 1e6, 2 * v["rp"] * v["rp_err"] * 1e6


def metrics(w, d, e, dz, ez, sig):
    diff = d - dz
    sl, st = stats(w, diff, sig)
    return {"slope": sl, "step": st, "mean": diff.mean(), "rms": np.std(diff), "err_ratio": np.median(e / ez)}


def main():
    with open(PKL, "rb") as fh:
        S = pickle.load(fh)
    base = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{H}/logs/s2_ld.csv")
    wlo, whi, sig = base.wave_low.values, base.wave_hi.values, base.sigma_bar.values
    wmid = 0.5 * (wlo + whi)
    d = xr.open_dataset(lcfile("pub"))
    ldq = d["exotic-ld_quad"].values
    d.close()
    u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
    # SPARTA: integration index of each kept row, times in BMJD - 59820
    idx = np.flatnonzero(~S["bad_rows"])
    t = np.asarray(S["times"]) - TIME_OFFSET
    tall = np.asarray(S["uncut_times"]) - TIME_OFFSET
    assert np.allclose(tall[idx], t)
    print("SPARTA integrations", len(tall), "kept by gather_and_filter", len(t), "time range", t.min(), t.max(), flush=True)
    keep_o = (idx >= TRIM) & ~((idx >= SPOT_FU_D[0]) & (idx < SPOT_FU_D[1]))
    keep_z = (idx >= TRIM) & ~((t >= WIN_Z[0]) & (t <= WIN_Z[1]))
    wave = np.asarray(S["wavelengths"])
    data = np.asarray(S["data"])
    x, y = np.asarray(S["x"]), np.asarray(S["y"])
    jobs, info = [], []
    for ib in range(len(wlo)):
        cols = (wave >= wlo[ib]) & (wave < whi[ib])
        lc = data[:, cols].sum(axis=1)
        info.append(int(cols.sum()))
        for rec, k in (("ours", keep_o), ("zhang", keep_z)):
            jobs.append((t[k], lc[k], ldq[ib], u_stag[ib], x[k], y[k], rec))
    # control: production light curves, the same two fits
    P = load(spot_int=None)
    pk_o = ~((P["idx"] >= SPOT_FU_D[0]) & (P["idx"] < SPOT_FU_D[1]))  # load() already applied the trim
    pk_z = ~((P["t"] >= WIN_Z[0]) & (P["t"] <= WIN_Z[1]))
    for ib in range(len(wlo)):
        f = P["flux"][ib]
        for rec, k in (("ours", pk_o), ("zhang", pk_z)):
            kk = k & np.isfinite(f)
            xp = P["xpos"][kk] if P["xpos"] is not None else np.zeros(kk.sum())
            jobs.append((P["t"][kk], f[kk], ldq[ib], u_stag[ib], xp, P["ypos"][kk], rec))
    with get_context("fork").Pool(NWORK) as pool:
        res = pool.map(one, jobs)
    nb = len(wlo)
    res = np.array(res).reshape(2, nb, 2, 2)  # source, bin, recipe, (depth, err)
    rows = []
    bins = pd.DataFrame({"wave": wmid, "ncols_sparta": info, "d_zhang": base.d_pub, "e_zhang": base.e_pub,
                         "d_prod_emcee": base.d_emcee, "e_prod_emcee": base.e_emcee})
    for si, src in enumerate((TAG, "production")):
        for ri, rec in enumerate(("ours", "zhang")):
            dd, ee = res[si, :, ri, 0], res[si, :, ri, 1]
            bins[f"d_{src}_{rec}"], bins[f"e_{src}_{rec}"] = dd, ee
            m = metrics(wmid, dd, ee, base.d_pub.values, base.e_pub.values, sig)
            rows.append({"source": src, "fit": rec, **m})
    m = metrics(wmid, base.d_emcee.values, base.e_emcee.values, base.d_pub.values, base.e_pub.values, sig)
    rows.append({"source": "production (shipped, emcee)", "fit": "ours", **m})
    for rec in ("ours", "zhang"):
        dd = bins[f"d_{TAG}_{rec}"] - bins[f"d_production_{rec}"]
        sl, st = stats(wmid, dd.values, sig)
        rows.append({"source": f"{TAG} - production", "fit": rec, "slope": sl, "step": st, "mean": dd.mean(),
                     "rms": dd.std(ddof=0), "err_ratio": np.nan})
    out = pd.DataFrame(rows)
    out.to_csv(f"{O}/sparta_run/score_{TAG}.csv", index=False)
    bins.to_csv(f"{O}/sparta_run/score_bins_{TAG}.csv", index=False)
    pd.set_option("display.width", 200)
    print(bins.round(1).to_string())
    print(out.round(2).to_string())


if __name__ == "__main__":
    main()
