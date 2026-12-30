"""HD 209458b NIRCam (F444W, F322W2): is the ours-minus-second-reduction depth shift an additive flux term?

Inputs: our Stage 4 pub SpecData (optspec, stdspec, skylev per pixel at the trace row) and the second Eureka!
reduction's spectroscopic light curves (Zenodo 22896242; Eureka! S4 'data' = masked mean of optspec per column, in
the same electrons per column per integration as ours).
Per bin of theirs:
  - level ratio median(ours)/median(theirs) (out of transit);
  - regression ours/theirs = a + b (t - tm) + c / theirs  -> c, an additive flux (e-/column) of ours relative to theirs;
  - predicted depth change from c: -d c / F_ours;
  - depths by one recipe (our orbit, our MPS-ATLAS coefficients held, our clip) of: ours optspec, ours stdspec (box),
    theirs, ours + skylev*k (background added back) to give the response of the depth to the background level;
  - our background within the aperture: skylev * (2 spec_hw + 1), and its own transit depth relative to the star's.
usage: hd209_flux.py NPROC
"""
import multiprocessing
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
ZU = f"{P}/records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload/light curves"
OUT = f"{P}/scratch/shared_shift"
CASES = {
    "F444W": dict(spec=f"{P}/data/inhouse_reductions/HD209458b_F444W/nrcalong/Stage4_pub/S4_2026-12-18_hd209458b_f444w_nrcalong_run1/ap5_bg15/S4_hd209458b_f444w_nrcalong_ap5_bg15_SpecData.h5",
                  theirs=f"{ZU}/HD209_f444w_Eureka_spectroscopic_light_curves.h5", key="data", hw=5),
    "F322W2": dict(spec=f"{P}/data/inhouse_reductions/HD209458b_F322W2/nrcalong/Stage4_pub/S4_2026-12-18_hd209458b_f322w2_nrcalong_run1/ap9_bg14/S4_hd209458b_f322w2_nrcalong_ap9_bg14_SpecData.h5",
                   theirs=f"{ZU}/HD209_f332w2_Eureka_spectroscopic_light_curves.h5", key="flux", hw=9),
}


def clip5(f):
    g = np.where(np.isfinite(f), f, np.nanmedian(f))
    r = g - median_filter(g, size=21, mode="nearest")
    return (np.abs(r) > 5 * 1.4826 * np.median(np.abs(r - np.median(r)))) | ~np.isfinite(f)


def job(a):
    t, f, e, m, orb, u, clip = a
    d, de, _, _ = L.fit_channel(t, f, e, m, orb, u, clip=clip)
    return d, de


def binmean(arr, mask, w, lo, hi):
    x = np.where(mask, np.nan, arr)
    return np.array([np.nanmean(x[:, (w >= a) & (w < b)], axis=1) for a, b in zip(lo, hi)])


def additive(t, ours, theirs, good):
    """ours/theirs = a + b (t - tm) + c / theirs; returns c, its error, a."""
    g = good & np.isfinite(ours) & np.isfinite(theirs)
    r = ours[g] / theirs[g]
    tm = t[g].mean()
    X = np.column_stack([np.ones(g.sum()), t[g] - tm, 1.0 / theirs[g]])
    for _ in range(3):
        beta, *_ = np.linalg.lstsq(X, r, rcond=None)
        res = r - X @ beta
        s = 1.4826 * np.median(np.abs(res))
        k = np.abs(res) < 5 * s
        X, r = X[k], r[k]
    beta, *_ = np.linalg.lstsq(X, r, rcond=None)
    res = r - X @ beta
    cov = np.linalg.inv(X.T @ X) * np.var(res, ddof=3)
    return beta[2], np.sqrt(cov[2, 2]), beta[0]


def main():
    nproc = int(sys.argv[1])
    rows = []
    for filt, c in CASES.items():
        v = L.our_visit(f"HD209458b_{filt}", "nrcalong")
        with h5py.File(c["theirs"]) as h:
            tt = h["time"][()].astype(float)
            tf, te = h[c["key"]][()].astype(float), h["err"][()].astype(float)
            tmask = np.logical_not(h["nan_mask"][()].astype(bool))
            lo, hi = h["wave_low"][()].astype(float), h["wave_hi"][()].astype(float)
        with h5py.File(c["spec"]) as h:
            ot = h["time"][()].astype(float)
            om = h["optmask"][()] != 0
            w = h["wave_1d"][()]
            opt = binmean(h["optspec"][()].astype(float), om, w, lo, hi)
            std = binmean(h["stdspec"][()].astype(float), om, w, lo, hi)
            sky = binmean(h["skylev"][()].astype(float), om, w, lo, hi)
            oerr = np.array([np.sqrt(np.nansum(np.where(om, np.nan, h["opterr"][()])[:, (w >= a) & (w < b)] ** 2, axis=1))
                             / np.maximum(1, np.sum(~om[:, (w >= a) & (w < b)], axis=1)) for a, b in zip(lo, hi)])
        if ot.size != tt.size or np.nanmax(np.abs(ot - tt)) * 86400 > 1:
            raise ValueError(f"{filt}: time axes differ ({ot.size} vs {tt.size})")
        mid = 0.5 * (lo + hi)
        u = np.column_stack([np.interp(mid, v["wave"], v["ld"][:, k]) for k in (0, 1)])
        clip = v["clip"]
        bad_o = np.array([clip5(f) for f in opt])
        bad_t = tmask | np.array([clip5(f) for f in tf])
        nap = 2 * c["hw"] + 1
        sets = {"ours_opt": (opt, bad_o), "ours_box": (std, bad_o), "theirs": (tf, bad_t),
                "ours_plus_bg": (opt + sky * nap, bad_o), "sky_ap": (sky * nap, bad_o)}
        res = {}
        with multiprocessing.Pool(nproc) as pool:
            for name, (f, m) in sets.items():
                errs = oerr if name != "theirs" else te
                if name == "sky_ap":
                    errs = np.abs(np.nanmedian(f, axis=1))[:, None] * 1e-3 * np.ones_like(f)
                r = np.array(pool.map(job, [(ot, f[k], errs[k], m[k], v["orbit"], u[k], clip) for k in range(len(lo))]))
                res[name] = r
        print(f"== HD 209458b {filt}: {len(lo)} bins {lo.min():.3f}-{hi.max():.3f} um, aperture {nap} rows, "
              f"clip {clip}, n {ot.size}")
        good = np.ones(ot.size, bool)
        for a, b in clip:
            good[a:b] = False
        for k in range(len(lo)):
            g = good & ~bad_o[k] & ~bad_t[k]
            ck, cke, a = additive(ot, opt[k], tf[k], g)
            F = np.nanmedian(opt[k][g])
            rows.append(dict(
                filt=filt, wave=mid[k], F_ours=F, F_theirs=np.nanmedian(tf[k][g]), ratio=F / np.nanmedian(tf[k][g]),
                sky_ap=np.nanmedian(sky[k][g]) * nap, sky_frac=np.nanmedian(sky[k][g]) * nap / F,
                c_add=ck, c_add_err=cke, c_over_F=ck / F,
                d_ours=res["ours_opt"][k, 0] * 1e6, e_ours=res["ours_opt"][k, 1] * 1e6,
                d_box=res["ours_box"][k, 0] * 1e6, d_theirs=res["theirs"][k, 0] * 1e6, e_theirs=res["theirs"][k, 1] * 1e6,
                d_plus_bg=res["ours_plus_bg"][k, 0] * 1e6, d_sky=res["sky_ap"][k, 0] * 1e6,
            ))
        df = pd.DataFrame([r for r in rows if r["filt"] == filt])
        df["dd"] = df.d_ours - df.d_theirs
        df["dd_pred_add"] = -df.d_theirs * df.c_add / (df.F_ours)
        wgt = 1 / (df.e_ours**2 + df.e_theirs**2)
        wm = lambda x: np.sum(wgt * x) / np.sum(wgt)  # noqa: E731
        sem = lambda x: np.std(x, ddof=1) / np.sqrt(len(x))  # noqa: E731
        print(f"  ours - theirs: {wm(df.dd):+.1f} +- {sem(df.dd):.1f} ppm (median {np.median(df.dd):+.1f})")
        print(f"  additive c/F of ours vs theirs: median {np.median(df.c_over_F)*1e3:+.3f} e-3; predicted depth change "
              f"{wm(df.dd_pred_add):+.1f} ppm; corr(dd, pred) {np.corrcoef(df.dd, df.dd_pred_add)[0,1]:.3f}")
        print(f"  level ratio ours/theirs: median {np.median(df.ratio):.5f} (min {df.ratio.min():.5f}, max {df.ratio.max():.5f})")
        print(f"  our background in the aperture: {np.median(df.sky_frac)*1e3:.2f} e-3 of the flux "
              f"(range {df.sky_frac.min()*1e3:.2f}-{df.sky_frac.max()*1e3:.2f}); its transit depth over the star's: "
              f"median {np.median(df.d_sky/df.d_ours):.3f}")
        print(f"  box minus optimal: {wm(df.d_box - df.d_ours):+.1f} +- {sem(df.d_box - df.d_ours):.1f} ppm")
        print(f"  ours with the background added back minus ours: {wm(df.d_plus_bg - df.d_ours):+.1f} ppm "
              f"(a whole-background error; the shift needs a fraction {wm(df.dd)/wm(df.d_plus_bg - df.d_ours):+.2f} of it)")
        print(f"  dd/d per bin vs F (additive predicts dd/d = -c/F): corr(dd/d, 1/F) {np.corrcoef(df.dd/df.d_theirs, 1/df.F_ours)[0,1]:+.3f}; "
              f"dd blue half {wm(df.dd[df.wave < np.median(df.wave)]):+.1f}, red half {wm(df.dd[df.wave >= np.median(df.wave)]):+.1f}")
    pd.DataFrame(rows).to_csv(f"{OUT}/hd209_flux.csv", index=False)


if __name__ == "__main__":
    main()
