"""WASP-39b SOSS order 1: is ours-minus-ERS-box an additive flux term?

Light curves on our bins from: our exoTEDRF box spectra (second pass, the production one; and the first pass),
the ERS supreme-SPOON box spectra (Zenodo 7709712). One recipe (Carter orbit and coefficients, quadratic or linear
baseline, 5-sigma running-median clip), as scratch/depth_offsets/round2/wasp39_soss_stage3.py.
Reports:
  - depth differences, linear and quadratic baselines, blue/red halves, slope per um;
  - kappa (ratio regression on a transit-shaped term with a quadratic baseline), per bin and white, white error from
    the residual scatter;
  - kappa_k/d_k against A/F_k (constant additive flux per column; F_k their electrons per column per integration)
    and against B (fractional scaling): amplitudes and chi2;
  - our first pass minus second pass;
  - the residual background in our deep frame (median of pixels > 30 rows from every order's trace, per column) and
    the additive flux it puts in our 35-row box, as a fraction of the box flux, with the depth change it predicts.
usage: w39_soss.py
"""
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


def ours_box(path):
    with fits.open(path) as x:
        wl = 0.5 * (x[1].data + x[2].data)
        return x[9].data.astype(float), np.nanmedian(wl, axis=0), x[3].data.astype(float), x[4].data.astype(float)


def main():
    v = L.our_visit("WASP-39b_SOSS", "order1")
    with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order1/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rld, rlo = h["exotic-ld_quad"][()].astype(float), h["wave_low"][()].astype(float)
    idx = [int(np.argmin(np.abs(rlo - a))) for a in v["lo"]]
    kld = rld[idx]
    co = W.carter_orbit(v["orbit"]["t0"])
    lo, hi = v["lo"], v["hi"]
    n = len(lo)
    sets = {}
    for name in ("secondpass", "firstpass"):
        t, wl, fl, fe = ours_box(f"{EX}/{name}/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits")
        t = t - 2400000.5 if t[0] > 2.4e6 else t
        f, e, _ = S3.binned(t, wl, fl, fe, lo, hi)
        sets[name] = (t, f, e)
    with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h:
        fl, fe = h["flux_order_1"][()], h["flux_err_order_1"][()]
        wl = 0.5 * (h["wavelength_lower_order_1"][0] + h["wavelength_upper_order_1"][0])
        tb = h["time"][()].astype(float)
    tb = tb - 2400000.5 if tb[0] > 2.4e6 else tb
    f, e, ncol = S3.binned(tb, wl, fl, fe, lo, hi)
    sets["ERS box"] = (tb, f, e)
    t0 = sets["secondpass"][0]
    print(f"WASP-39b SOSS order 1: {n} bins {lo.min():.3f}-{hi.max():.3f} um; our times {t0[0]:.5f}..{t0[-1]:.5f} "
          f"n {t0.size}; ERS box {tb[0]:.5f}..{tb[-1]:.5f} n {tb.size}; max |dt| {np.max(np.abs(t0-tb))*86400:.1f} s")
    t = t0  # one time axis for every set (the ERS axis is the same to the printed |dt|)
    masks = {k: np.array([S3.clip5(x) for x in s[1]]) for k, s in sets.items()}
    dep = {}
    for quad in (False, True):
        for k, s in sets.items():
            dep[(k, quad)] = L.fit_all(t, s[1], s[2], masks[k], co, kld, quad=quad)[:2]
    eo, ep = v["e_ours"], v["e_pub"]
    mid = v["wave"]
    blue = mid < np.median(mid)
    for quad in (False, True):
        for a, b in (("secondpass", "ERS box"), ("firstpass", "secondpass")):
            dd = (dep[(a, quad)][0] - dep[(b, quad)][0]) * 1e6
            wg = 1 / (eo**2 + ep**2)
            hm = lambda s: np.sum(wg[s] * dd[s]) / np.sum(wg[s])  # noqa: E731
            sl = np.polyfit(mid, dd, 1, w=np.sqrt(wg))
            print(f"  {'quad' if quad else 'lin '} {a} - {b}: {hm(np.ones(n, bool)):+.1f} +- "
                  f"{np.std(dd, ddof=1)/np.sqrt(n):.1f} (bin scatter) ppm; blue {hm(blue):+.1f} red {hm(~blue):+.1f}; "
                  f"slope {sl[0]:+.1f} ppm/um")
    # kappa: ours (second pass) / ERS box
    fo, ft = sets["secondpass"][1], sets["ERS box"][1]
    kap, ekap, resid = np.zeros(n), np.zeros(n), []
    dth = dep[("ERS box", False)][0]
    for k in range(n):
        g = ~masks["secondpass"][k] & ~masks["ERS box"][k]
        tr = K.transit(t, co, kld[k], dth[k])
        kap[k], ekap[k], rr = K.kappa(t, fo[k] / ft[k], tr, g)
        resid.append(rr)
    resid = np.array(resid)
    ok = np.all(np.isfinite(resid), axis=0)
    cc = np.corrcoef(resid[:, ok])
    offd = cc[~np.eye(n, dtype=bool)]
    allg = ~masks["secondpass"].any(0) & ~masks["ERS box"].any(0)
    O, T = np.nansum(fo, 0), np.nansum(ft, 0)
    dW = np.average(dth, weights=1 / dep[("ERS box", False)][1] ** 2)
    uW = np.average(kld, axis=0, weights=np.nansum(ft, axis=1))
    kW, ekW, _ = K.kappa(t, O / T, K.transit(t, co, uW, dW), allg)
    print(f"  kappa (depth change of ours vs ERS box, ppm; quadratic baseline): white {kW*1e6:+.1f} +- {ekW*1e6:.1f}; "
          f"per-bin weighted mean {np.average(kap, weights=1/ekap**2)*1e6:+.1f} +- {1/np.sqrt(np.sum(1/ekap**2))*1e6:.1f}"
          f" (independent-bin error); between-bin residual correlation median {np.median(offd):+.3f}")
    F = np.array([np.nanmedian(x) for x in ft]) / ncol  # their electrons per column per integration
    rel, erel = kap / dth, ekap / dth
    (A, eA, cA), (B, eB, cB) = K.forms(rel, erel, F)
    print(f"  kappa_k/d_k = -c/F_k: c {-A:+.1f} +- {eA:.1f} e-/column/integration (chi2 {cA:.1f}); = B: "
          f"{B*1e3:+.3f} +- {eB*1e3:.3f} e-3 (chi2 {cB:.1f}); dof {n-1}; F {F.min():.0f}-{F.max():.0f}")
    # residual background in our deep frame
    with fits.open(f"{EX}/firstpass/pipeline_outputs_directory/Stage2/jw01366001001_04101_00001_nis_deepframe.fits") as x:
        deep = x[1].data.astype(float)
    cen = pd.read_csv(f"{EX}/firstpass/pipeline_outputs_directory/Stage2/jw01366001001_04101_00001_nis_centroids.csv",
                      comment="#")
    rows = np.arange(deep.shape[0])[:, None]
    far = np.ones_like(deep, bool)
    for col in ("ypos o1", "ypos o2", "ypos o3"):
        y = cen[col].to_numpy()
        far &= ~(np.abs(rows - y[None, :]) < 30) | ~np.isfinite(y)[None, :]
    resbg = np.array([np.nanmedian(deep[far[:, j], j]) if far[:, j].sum() > 10 else np.nan for j in range(deep.shape[1])])
    y1 = cen["ypos o1"].to_numpy()
    box = np.abs(rows - y1[None, :]) <= 17
    boxflux = np.nansum(np.where(box, deep, 0), axis=0)
    frac = 35 * resbg / boxflux
    _, wl2, _, _ = ours_box(f"{EX}/secondpass/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits")
    fb = np.array([np.nanmedian(frac[(wl2 >= a) & (wl2 < b)]) for a, b in zip(lo, hi)])
    nfar = far.sum(0)
    print(f"  deep-frame residual background (> 30 rows from every trace): median {np.nanmedian(resbg):+.3f} "
          f"(per-column 5-95 % {np.nanpercentile(resbg, 5):+.3f} to {np.nanpercentile(resbg, 95):+.3f}; deep-frame units); "
          f"columns with >10 such pixels {np.sum(nfar > 10)}")
    print(f"  that residual in the 35-row box as a fraction of the box flux, per bin: median {np.nanmedian(fb)*1e3:+.3f} e-3 "
          f"(blue half {np.nanmedian(fb[blue])*1e3:+.3f}, red half {np.nanmedian(fb[~blue])*1e3:+.3f}); predicted depth "
          f"change -d*frac: weighted mean {np.nansum(-dth*fb/(eo**2+ep**2))/np.nansum(np.isfinite(fb)/(eo**2+ep**2))*1e6:+.1f} ppm")
    pd.DataFrame(dict(wave=mid, F_ers_per_col=F, d_ers=dth * 1e6, kappa_ppm=kap * 1e6, e_kappa_ppm=ekap * 1e6,
                      dd_lin=(dep[("secondpass", False)][0] - dth) * 1e6,
                      dd_quad=(dep[("secondpass", True)][0] - dep[("ERS box", True)][0]) * 1e6,
                      dd_pass=(dep[("firstpass", False)][0] - dep[("secondpass", False)][0]) * 1e6,
                      resbg_frac=fb)).to_csv(f"{OUT}/w39_soss.csv", index=False)


if __name__ == "__main__":
    main()
