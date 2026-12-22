"""Score a SPARTA-format F444W light-curve pickle (data.pkl or an arm) on HD 189733b F444W against Zhang et al. 2025.

Bins: Zhang's 50 nm bins that production has (21, 3.90-4.95 um), summed on the pickle's own wavelength solution
(wave >= lo and < hi; columns that are 0 in every integration are left out). Integrations kept: SPARTA's (bad_rows)
and the production start trim (integration >= 660). No spot mask (Zhang mask the starspot only for F322W2,
zhang25_hd189.txt:236-238). Two fits, each also applied to our production light curves as the control:
  ours:  f444w_slope/fitlib.Fitter, the production model (multiplicative linear * exponential ramp), production orbit,
         production limb darkening fixed.
  zhang: Zhang eq. 1 additive form with cx x + cy y (zhang25_hd189.txt:228-232), a/R* and b averaged over both filters
         (:244-248), Stagger u1 fixed, u2 free (:312-317); fitlib322.Fitter(additive=True). Production has no x.
Errors per point: point-to-point scatter / sqrt 2. Metrics against Zhang's table: slope (weights 1/sigma_bar), mean
offset, inverse-variance mean offset, rms about the mean, median error ratio.
usage: score444.py PKL TAG [NWORK]   writes sparta444/score_<TAG>.csv and score_bins_<TAG>.csv
"""
import pickle
import sys
from multiprocessing import get_context

import numpy as np
import pandas as pd

F = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f444w_slope"
H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope"
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444"
sys.path.insert(0, F)
import fitlib as f4  # noqa: E402

sys.path.insert(0, H)
import fitlib322 as f3  # noqa: E402

A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
ORB_Z = {"t0": f4.ORBIT["t0"], "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}


def bins():
    base = pd.read_csv(f"{F}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{F}/logs/s2_ld.csv")
    w = base.wave.to_numpy()
    return base, w - 0.025, w + 0.025, ld[["u1_stag", "u2_stag"]].to_numpy()


def stats(w, d, sig):
    x = w - w.mean()
    return np.polyfit(x, d, 1, w=1 / sig)[0], d.mean(), np.average(d, weights=1 / sig**2)


def one(a):
    t, f, u_prod, u_stag, x, y, recipe = a
    e = np.full(len(f), np.std(np.diff(f[np.isfinite(f)])) / np.sqrt(2))
    if recipe == "ours":
        v = f4.Fitter(t, f, e, u_prod).fit()
    else:
        xp = x if (x is not None and np.std(x) > 0) else None
        v = f3.Fitter(t, f, e, u_stag, orbit=ORB_Z, additive=True, xpos=xp, ypos=y).fit(fit_u2=True)
    return v["rp"] ** 2 * 1e6, 2 * v["rp"] * v["rp_err"] * 1e6


def pkl_lcs(path, wlo, whi):
    """Binned light curves of a SPARTA-format pickle on the kept integrations >= CLIP."""
    with open(path, "rb") as fh:
        Sd = pickle.load(fh)
    idx = np.flatnonzero(np.logical_not(Sd["bad_rows"]))
    t = np.asarray(Sd["times"]) - f4.TIME_OFFSET
    k = idx >= f4.CLIP
    wave = np.asarray(Sd["wavelengths"])
    data = np.asarray(Sd["data"])
    used = np.any(data != 0.0, axis=0)
    lcs = np.array([data[:, (wave >= lo) & (wave < hi) & used].sum(axis=1) for lo, hi in zip(wlo, whi)])
    return t[k], lcs[:, k], np.asarray(Sd["x"])[k], np.asarray(Sd["y"])[k], Sd, idx[k]


def main():
    pkl, tag = sys.argv[1], sys.argv[2]
    nwork = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    base, wlo, whi, u_stag = bins()
    wmid, sig = base.wave.to_numpy(), base.sigma_bar.to_numpy()
    P = f4.load()
    u_prod = P["ld_quad"]
    t, lcs, x, y, Sd, _ = pkl_lcs(pkl, wlo, whi)
    print(tag, "integrations kept", len(t), flush=True)
    jobs = []
    for ib in range(len(wlo)):
        for rec in ("ours", "zhang"):
            jobs.append((t, lcs[ib], u_prod[ib], u_stag[ib], x, y, rec))
    for ib in range(len(wlo)):
        for rec in ("ours", "zhang"):
            jobs.append((P["t"], P["flux"][ib], u_prod[ib], u_stag[ib], None, P["ypos"], rec))
    with get_context("fork").Pool(nwork) as pool:
        res = np.array(pool.map(one, jobs)).reshape(2, len(wlo), 2, 2)
    dz, ez = base.d_pub.to_numpy(), base.e_pub.to_numpy()
    out = pd.DataFrame({"wave": wmid, "d_zhang": dz, "e_zhang": ez})
    rows = []
    for si, src in enumerate((tag, "production")):
        for ri, rec in enumerate(("ours", "zhang")):
            d, e = res[si, :, ri, 0], res[si, :, ri, 1]
            out[f"d_{src}_{rec}"], out[f"e_{src}_{rec}"] = d, e
            sl, mn, wm = stats(wmid, d - dz, sig)
            rows.append({"source": src, "fit": rec, "slope": sl, "mean": mn, "wmean": wm, "rms": np.std(d - dz - mn),
                         "err_ratio": np.median(e / ez)})
    for ri, rec in enumerate(("ours", "zhang")):
        dd = res[0, :, ri, 0] - res[1, :, ri, 0]
        sl, mn, wm = stats(wmid, dd, sig)
        rows.append({"source": f"{tag} - production", "fit": rec, "slope": sl, "mean": mn, "wmean": wm,
                     "rms": np.std(dd - mn), "err_ratio": np.nan})
    sl, mn, wm = stats(wmid, base.d_emcee.to_numpy() - dz, sig)
    rows.append({"source": "production (shipped emcee)", "fit": "ours", "slope": sl, "mean": mn, "wmean": wm,
                 "rms": np.std(base.d_emcee.to_numpy() - dz - mn), "err_ratio": np.median(base.e_emcee / ez)})
    summ = pd.DataFrame(rows)
    summ.to_csv(f"{S}/score_{tag}.csv", index=False)
    out.to_csv(f"{S}/score_bins_{tag}.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.round(1).to_string())
    print(summ.round(2).to_string())


if __name__ == "__main__":
    main()
