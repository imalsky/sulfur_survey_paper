"""Item 4: evidence on SPARTA's row-by-row (1/f) subtraction, per visit, from box spectra with (row_eu) and without
(eu) the row step, both with our column-line background after it. Changes nothing in production.

Per visit, on the production bins (Stage 4 pub grid) and production trim and masks:
  scatter   point-to-point scatter, white light and per bin, both arms
  paired    per-bin depth change row_eu - eu from the paired regression of (row_eu/med - eu/med) on
            X = [1, t, ramp (if the production model has one, r1 from the white fit), -s(t)], s the transit shape;
            summarised as mean, slope (weights 1/sigma_bin) and high-pass rms (rms about a straight line in wavelength)
  corr      residual correlation between channels: mean off-diagonal Pearson correlation of the per-bin residuals
            (linear fit on X), and the share of residual variance in the first principal component
  transit   the white-light transit-shaped part of the row step, (row_eu - eu)/F regressed on X: ppm of F
  inject    (when the arrays carry *_inj arms) recovered injected depth, row_eu minus eu, each against its own
            no-injection arm
Errors: moving-block bootstrap of integrations (20-integration blocks, NBOOT draws, the same blocks in every bin).
usage: item4_rowstep.py VISIT [NBOOT]      VISIT in hd189_f444w, hd189_f322w2, hd209_f444w
Writes logs/item4_<VISIT>.log (stdout) and out_item4/<VISIT>_bins.csv, <VISIT>_summary.csv.
"""
import glob
import os
import sys

import batman
import h5py
import numpy as np
import pandas as pd
import xarray as xr

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
O = f"{P}/scratch/overnight/item1"
VISIT = sys.argv[1]
NBOOT = int(sys.argv[2]) if len(sys.argv) > 2 else 500
BLOCK = 20

if VISIT == "hd189_f444w":
    TOP = f"{P}/data/inhouse_reductions/HD189733b_F444W"
    SRC = sorted(glob.glob(f"{P}/scratch/nircam_miri_diffs/item1/outbg/seg*.npz"))
    AP, TOFF, TRIM, SPOT, RAMP = "ap5_bg15", 59816.0, 660, None, True
    ORB = {"t0": 0.5005371112856665, "a": 8.89726281449208, "inc": 85.72814360566859, "per": 2.21857567}
elif VISIT == "hd189_f322w2":
    TOP = f"{P}/data/inhouse_reductions/HD189733b_F322W2"
    SRC = sorted(glob.glob(f"{O}/out/seg*.npz"))
    AP, TOFF, TRIM, SPOT, RAMP = "ap9_bg14", 59820.0, 879, (6500, 7201), True
    ORB = {"t0": 0.9377521653805161, "a": 8.924053991284568, "inc": 85.75820124270514, "per": 2.21857567}
elif VISIT == "hd209_f444w":
    TOP = f"{P}/data/inhouse_reductions/HD209458b_F444W"
    SRC = sorted(glob.glob(f"{O}/out_item4/hd209_cal/*calints.npz"))
    AP, TOFF, TRIM, SPOT, RAMP = "ap5_bg15", 59889.0, 440, None, False
    ORB = {"t0": 0.726463022955, "a": 8.804419071283492, "inc": 86.6900809675462, "per": 3.52474859}
else:
    raise SystemExit(f"unknown visit {VISIT}")


def shape(t, rp=0.12, u=(0.1, 0.1)):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = ORB["t0"], ORB["per"], rp, ORB["a"], ORB["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    lc = batman.TransitModel(p, t).light_curve(p)
    return (1 - lc) / rp**2


def p2p(f):
    f = f / np.nanmedian(f)
    return np.nanstd(np.diff(f)) / np.sqrt(2) * 1e6


def lsq(X, y):
    return np.linalg.lstsq(X, y, rcond=None)[0]


def main():
    os.makedirs(f"{O}/out_item4", exist_ok=True)
    z = [dict(np.load(f)) for f in SRC]
    keys = [k for k in z[0] if k in ("eu", "row_eu", "eu_inj", "row_eu_inj")]
    # process_cal444.py normalised the injected shape per file by that file's own maximum: a file outside the
    # injected transit got 0/0 = NaN for s and NaN injected arms. Those files carry no injection: s = 0 and the
    # injected arms equal the plain ones. Files inside it carry the per-file-normalised shape, which is what was
    # injected and is the regressor below.
    nrep = 0
    for s in z:
        if "s_inj" in s and not np.isfinite(s["s_inj"]).any():
            s["s_inj"] = np.zeros_like(s["s_inj"])
            s["eu_inj"], s["row_eu_inj"] = s["eu"].copy(), s["row_eu"].copy()
            nrep += 1
    if nrep:
        print(f"{nrep} of {len(z)} files outside the injected transit: injection set to 0", flush=True)
    cat = {k: np.concatenate([s[k] for s in z]).astype(np.float64) for k in keys}
    t = np.concatenate([s["time"] for s in z]) - TOFF
    with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/{AP}/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
    assert wave.size == cat["eu"].shape[1], (wave.size, cat["eu"].shape)
    d = xr.open_dataset(glob.glob(f"{TOP}/nrcalong/Stage4_pub/S4_*/{AP}/*LCData.h5")[0])
    wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
    d.close()
    n = len(t)
    keep = np.ones(n, bool)
    keep[:TRIM] = False
    if SPOT:
        keep[SPOT[0]:SPOT[1]] = False
    good = np.all([np.isfinite(cat[k]).all(0) for k in keys], axis=0)
    wmid = 0.5 * (wlo + whi)
    nb = len(wlo)
    tk = t[keep]
    print(f"{VISIT}: {n} integrations, {keep.sum()} kept, {good.sum()} of {good.size} columns finite, {nb} bins",
          flush=True)
    # white light: ramp rate from the eu arm (grid), then the design matrix
    wl = {k: cat[k][keep][:, good].sum(1) for k in keys}
    s_w = shape(tk, u=ldq[nb // 2])
    tl = tk - tk.mean()
    if RAMP:
        best = None
        for r1 in np.geomspace(5, 100, 40):
            X = np.c_[np.ones_like(tk), tl, np.exp(-r1 * (tk - tk[0])), -s_w]
            y = wl["eu"] / np.median(wl["eu"])
            c = lsq(X, y)
            chi = np.sum((y - X @ c) ** 2)
            if best is None or chi < best[0]:
                best = (chi, r1)
        r1 = best[1]
    out = {"visit": VISIT}

    def design(s):
        cols = [np.ones_like(tk), tl] + ([np.exp(-r1 * (tk - tk[0]))] if RAMP else []) + [-s]
        return np.vstack(cols).T

    # per bin light curves
    lcs, Xs = {k: [] for k in keys}, []
    for ib in range(nb):
        c = (wave >= wlo[ib]) & (wave < whi[ib]) & good
        for k in keys:
            lcs[k].append(cat[k][keep][:, c].sum(1))
        Xs.append(design(shape(tk, u=ldq[ib])))
    lcs = {k: np.array(v) for k, v in lcs.items()}
    # 1. scatter
    out["white_p2p_eu"], out["white_p2p_row"] = p2p(wl["eu"]), p2p(wl["row_eu"])
    rat = np.array([p2p(lcs["row_eu"][ib]) / p2p(lcs["eu"][ib]) for ib in range(nb)])
    out["bin_p2p_ratio_median"], out["bin_p2p_ratio_min"], out["bin_p2p_ratio_max"] = np.median(rat), rat.min(), rat.max()

    # 2. paired change and 3. residual correlation, 4. transit part
    def stats_on(sel):
        dch, sig, res = np.empty(nb), np.empty(nb), {k: [] for k in ("eu", "row_eu")}
        dinj = np.full(nb, np.nan)
        for ib in range(nb):
            X = Xs[ib][sel]
            fe = lcs["eu"][ib][sel] / np.median(lcs["eu"][ib][sel])
            fr = lcs["row_eu"][ib][sel] / np.median(lcs["row_eu"][ib][sel])
            ce, cr = lsq(X, fe), lsq(X, fr)
            dch[ib] = (cr[-1] - ce[-1]) * 1e6
            r = fe - X @ ce
            cov = np.linalg.inv(X.T @ X) * np.var(r)
            sig[ib] = np.sqrt(cov[-1, -1]) * 1e6
            res["eu"].append(r)
            res["row_eu"].append(fr - X @ cr)
            if "eu_inj" in lcs:
                ei = lcs["eu_inj"][ib][sel] / lcs["eu"][ib][sel]
                ri = lcs["row_eu_inj"][ib][sel] / lcs["row_eu"][ib][sel]
                si = sinj[sel]
                Xi = np.c_[np.ones_like(si), tl[sel], -si]
                dinj[ib] = (lsq(Xi, ri)[-1] - lsq(Xi, ei)[-1])
        return dch, sig, res, dinj

    sinj = None
    if "eu_inj" in lcs:
        sinj = np.concatenate([s["s_inj"] for s in z])[keep]
    allsel = np.arange(keep.sum())
    dch, sig, res, dinj = stats_on(allsel)

    def summarise(dch, sig):
        x = wmid - wmid.mean()
        sl = np.polyfit(x, dch, 1, w=1 / sig)
        hp = np.std(dch - np.polyval(sl, x))
        return np.average(dch, weights=1 / sig**2), sl[0], hp

    m, sl, hp = summarise(dch, sig)
    out.update({"paired_mean": m, "paired_slope": sl, "paired_hp_rms": hp, "median_bin_sigma": np.median(sig)})
    for k in ("eu", "row_eu"):
        R = np.array(res[k])
        C = np.corrcoef(R)
        out[f"corr_mean_{k}"] = C[~np.eye(nb, dtype=bool)].mean()
        ev = np.linalg.eigvalsh(np.cov(R))
        out[f"pc1_share_{k}"] = ev[-1] / ev.sum()
    # white transit part of the row step, ppm of F
    Xw = design(s_w)
    dw = (wl["row_eu"] - wl["eu"]) / np.median(wl["eu"])
    sn = s_w / s_w.max()  # 1 at mid-transit
    kap = lsq(np.c_[Xw[:, :-1], -sn], dw)[-1] * 1e6  # amplitude at mid-transit, ppm of F; > 0: dips in transit
    out["white_transit_part_ppmF"] = kap
    out["white_depth_change"] = (lsq(Xw, wl["row_eu"] / np.median(wl["row_eu"]))[-1]
                                 - lsq(Xw, wl["eu"] / np.median(wl["eu"]))[-1]) * 1e6
    if sinj is not None:
        out["inject_delta"] = 0.01
        out["inject_bias_mean_ppm"] = np.nanmean(dinj) * 1e6
        out["inject_bias_rel"] = np.nanmean(dinj) / 0.01
    # bootstrap
    rng = np.random.default_rng(20261222)
    nk = keep.sum()
    nblk = int(np.ceil(nk / BLOCK))
    B = []
    for b in range(NBOOT):
        st = rng.integers(0, nk - BLOCK + 1, nblk)
        sel = np.sort((st[:, None] + np.arange(BLOCK)[None, :]).ravel()[:nk])
        db, sb, _, _ = stats_on(sel)
        mm, ss, hh = summarise(db, sig)
        Xb = Xw[sel]
        kb = lsq(np.c_[Xb[:, :-1], -sn[sel]], dw[sel])[-1] * 1e6
        B.append((mm, ss, hh, kb))
    B = np.array(B)
    for j, k in enumerate(("paired_mean", "paired_slope", "paired_hp_rms", "white_transit_part_ppmF")):
        out[k + "_boot_std"] = B[:, j].std(ddof=1)
    tab = pd.DataFrame({"wave": wmid, "d_row_minus_eu": dch, "sigma_bin": sig, "p2p_ratio": rat,
                        "inject_bias": dinj})
    tab.to_csv(f"{O}/out_item4/{VISIT}_bins.csv", index=False)
    S = pd.Series(out)
    S.to_csv(f"{O}/out_item4/{VISIT}_summary.csv", header=False)
    pd.set_option("display.width", 200)
    print(tab.round(2).to_string())
    print(S.to_string())


if __name__ == "__main__":
    main()
