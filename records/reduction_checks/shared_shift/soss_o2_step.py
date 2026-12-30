"""WASP-39b SOSS, two out-of-sample checks of the additive reading of ours vs the ERS supreme-SPOON box.
1. Order 2: kappa_k (depth change of ours vs ERS box, quadratic baseline) on our order-2 bins, and the shift predicted
   from the order-1 fits: (a) kappa/d = -1.892 / F_col (F_col our box rate per column), (b) kappa/d = -1.068e-2 * bg/F
   (bg our background model in the box, as soss_bgform.py).
2. Column step: out-of-transit median of ours (rate) over ERS box (electrons) per detector column, order 1, columns
   450-1000; a smooth (quadratic) trend is fitted on 450-640 and 780-1000 and the mean departure on 660-760 (where
   the background model in our box rises by 60 %) is reported, with the departure an additive background error of
   1 % of our background would make there.
3. Slopes of the order-1 depth change per um with errors (polyfit cov, scaled).
usage: soss_o2_step.py"""
import sys

import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift")
import hd209_kappa as K  # noqa: E402
import lib as L  # noqa: E402
import run_wasp39b as W  # noqa: E402
import wasp39_soss_stage3 as S3  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
EX = f"{P}/data/inhouse_reductions/WASP-39b_SOSS/exotedrf"
OUT = f"{P}/scratch/shared_shift"


def main():
    x = fits.open(f"{EX}/secondpass/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits")
    t = x[9].data.astype(float)
    t = t - 2400000.5 if t[0] > 2.4e6 else t
    m = np.load(f"{P}/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
    cen = pd.read_csv(f"{EX}/firstpass/pipeline_outputs_directory/Stage2/jw01366001001_04101_00001_nis_centroids.csv",
                      comment="#")
    rows = np.arange(256)[:, None]
    h = h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5")
    # 1. order 2
    v = L.our_visit("WASP-39b_SOSS", "order2")
    with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order2/R100/S4_wasp39b_ap0_bg0_LCData.h5") as r:
        rld, rlo = r["exotic-ld_quad"][()].astype(float), r["wave_low"][()].astype(float)
    kld = rld[[int(np.argmin(np.abs(rlo - a))) for a in v["lo"]]]
    co = W.carter_orbit(v["orbit"]["t0"])
    wl2 = np.nanmedian(0.5 * (x[5].data + x[6].data), 0)
    fo, eo, nco = S3.binned(t, wl2, x[7].data.astype(float), x[8].data.astype(float), v["lo"], v["hi"])
    wt = 0.5 * (h["wavelength_lower_order_2"][0] + h["wavelength_upper_order_2"][0])
    ft, et, _ = S3.binned(t, wt, h["flux_order_2"][()], h["flux_err_order_2"][()], v["lo"], v["hi"])
    mo = np.array([S3.clip5(f) for f in fo])
    mt = np.array([S3.clip5(f) for f in ft])
    dth = L.fit_all(t, ft, et, mt, co, kld)[0]
    n = len(v["lo"])
    kap, ekap = np.zeros(n), np.zeros(n)
    for k in range(n):
        kap[k], ekap[k], _ = K.kappa(t, fo[k] / ft[k], K.transit(t, co, kld[k], dth[k]), ~mo[k] & ~mt[k])
    y2 = cen["ypos o2"].to_numpy()
    box2 = (np.abs(rows - y2[None, :]) <= 17) & np.isfinite(y2)[None, :]
    bg2 = np.nansum(np.where(box2, m, 0), 0) * 5.08 / 5.494
    bgk = np.array([np.nansum(bg2[(wl2 >= a) & (wl2 < b)]) for a, b in zip(v["lo"], v["hi"])])
    Fk = np.nanmedian(fo, axis=1)
    w = 1 / ekap**2
    meas = np.sum(w * kap) / np.sum(w)
    pa = np.sum(w * (-1.892 / (Fk / nco) * dth)) / np.sum(w)
    pb = np.sum(w * (-1.068e-2 * bgk / Fk * dth)) / np.sum(w)
    print(f"order 2: {n} bins {v['lo'].min():.3f}-{v['hi'].max():.3f} um; measured kappa (ours - ERS box, quadratic) "
          f"weighted mean {meas*1e6:+.1f} +- {1/np.sqrt(w.sum())*1e6:.1f} ppm (independent-bin error); predicted from "
          f"order 1: constant per column {pa*1e6:+.1f}, background fraction {pb*1e6:+.1f}; our background/flux "
          f"median {np.median(bgk/Fk):.3f}")
    # 2. column step, order 1
    fo1 = x[3].data.astype(float)
    ft1 = h["flux_order_1"][()].astype(float)
    v1 = L.our_visit("WASP-39b_SOSS", "order1")
    co1 = W.carter_orbit(v1["orbit"]["t0"])
    tr = K.transit(t, co1, [0.1, 0.2], 0.021)
    oot = tr == 1
    ratio = np.nanmedian(fo1[oot] / ft1[oot], axis=0)
    y1 = cen["ypos o1"].to_numpy()
    bg1 = np.nansum(np.where(np.abs(rows - y1[None, :]) <= 17, m, 0), 0) * 5.08 / 5.494
    F1 = np.nanmedian(fo1[oot], axis=0)
    cols = np.arange(2048)
    side = ((cols >= 450) & (cols <= 640)) | ((cols >= 780) & (cols <= 1000))
    mid = (cols >= 660) & (cols <= 760)
    ok = np.isfinite(ratio)
    for name, sel in (("ratio", side & ok),):
        c = np.polyfit(cols[sel], ratio[sel], 2)
        res = ratio - np.polyval(c, cols)
        sc = np.std(res[sel], ddof=3)
        dep = np.nanmean(res[mid & ok]) / np.nanmean(ratio[mid & ok])
        e = sc / np.sqrt(np.sum(mid & ok)) / np.nanmean(ratio[mid & ok])
        # expected relative departure for a 1 % background error: 0.01 * bg/F minus its smooth trend
        q = 0.01 * bg1 / F1
        cq = np.polyfit(cols[sel], q[sel], 2)
        eq = np.nanmean((q - np.polyval(cq, cols))[mid & ok])
        print(f"column step (order 1, out of transit, ours/ERS box): departure on columns 660-760 from a quadratic "
              f"through 450-640 and 780-1000: {dep*1e3:+.3f} +- {e*1e3:.3f} e-3 (per-column scatter {sc/np.nanmean(ratio[mid&ok])*1e3:.3f} e-3);"
              f" a 1 % under-subtraction of our background would give {eq*1e3:+.3f} e-3")
    print("  columns  ratio/trend-1 (e-3)  bg/F")
    for a in range(600, 820, 20):
        s = (cols >= a) & (cols < a + 20) & ok
        print(f"  {a}-{a+19}  {np.nanmean(res[s]/ratio[s])*1e3:+.3f}  {np.nanmean(bg1[s]/F1[s]):.3f}")
    # 3. slopes
    s1 = pd.read_csv(f"{OUT}/w39_soss.csv")
    hk = pd.read_csv(f"{OUT}/hd209_kappa.csv")
    for lab, wv, dd, e in (("SOSS o1 lin", s1.wave, s1.dd_lin, s1.e_kappa_ppm), ("SOSS o1 quad", s1.wave, s1.dd_quad, s1.e_kappa_ppm),
                           ("F444W lin", hk[hk.filt == "F444W"].wave, hk[hk.filt == "F444W"].dd_lin, hk[hk.filt == "F444W"].e_dd),
                           ("F444W quad", hk[hk.filt == "F444W"].wave, hk[hk.filt == "F444W"].dd_quad, hk[hk.filt == "F444W"].e_dd),
                           ("F322W2 lin", hk[hk.filt == "F322W2"].wave, hk[hk.filt == "F322W2"].dd_lin, hk[hk.filt == "F322W2"].e_dd),
                           ("F322W2 quad", hk[hk.filt == "F322W2"].wave, hk[hk.filt == "F322W2"].dd_quad, hk[hk.filt == "F322W2"].e_dd)):
        c, cov = np.polyfit(wv, dd, 1, w=1 / e, cov="unscaled")
        chi = np.sum(((dd - np.polyval(c, wv)) / e) ** 2) / (len(wv) - 2)
        print(f"slope {lab}: {c[0]:+.1f} +- {np.sqrt(cov[0,0]*max(1,chi)):.1f} ppm/um (reduced chi2 {chi:.2f}; "
              f"bins treated as independent)")


if __name__ == "__main__":
    main()
