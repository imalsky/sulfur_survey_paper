"""White-light ratio regressions (ours/theirs on a transit-shaped term), linear and quadratic baselines, for the three
comparisons; error from the white residual scatter (common-mode noise included). Also the per-bin forms test of
HD 209458b on kappa/d. usage: white.py"""
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift")
import hd209_flux as H  # noqa: E402
import hd209_kappa as K  # noqa: E402
import lib as L  # noqa: E402
import run_wasp39b as W  # noqa: E402
import w39_soss as WS  # noqa: E402
import wasp39_soss_stage3 as S3  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift"


def main():
    kt = pd.read_csv(f"{OUT}/hd209_kappa.csv")
    for filt, c in H.CASES.items():
        v = L.our_visit(f"HD209458b_{filt}", "nrcalong")
        with h5py.File(c["theirs"]) as h:
            tt = h["time"][()].astype(float)
            tf = h[c["key"]][()].astype(float)
            tmask = np.logical_not(h["nan_mask"][()].astype(bool))
            lo, hi = h["wave_low"][()], h["wave_hi"][()]
        with h5py.File(c["spec"]) as h:
            om = h["optmask"][()] != 0
            w = h["wave_1d"][()]
            opt = H.binmean(h["optspec"][()].astype(float), om, w, lo, hi)
        bad_o = np.array([H.clip5(f) for f in opt])
        bad_t = tmask | np.array([H.clip5(f) for f in tf])
        g = np.ones(tt.size, bool)
        for a, b in v["clip"]:
            g[a:b] = False
        g &= np.logical_not(bad_o.any(0)) & np.logical_not(bad_t.any(0))
        mid = 0.5 * (lo + hi)
        u = np.column_stack([np.interp(mid, v["wave"], v["ld"][:, k]) for k in (0, 1)])
        k = kt[kt.filt == filt]
        dW = np.average(k.d_theirs, weights=1 / k.e_dd**2) * 1e-6
        uW = np.average(u, axis=0, weights=np.nansum(opt, axis=1))
        tr = K.transit(tt, v["orbit"], uW, dW)
        for quad in (False, True):
            kw, ek, _ = K.kappa(tt, np.nansum(opt, 0) / np.nansum(tf, 0), tr, g, quad=quad)
            print(f"HD 209458b {filt} white, {'quadratic' if quad else 'linear'} baseline: ours - theirs "
                  f"{kw*1e6:+.1f} +- {ek*1e6:.1f} ppm ({kw/dW*1e3:+.2f} e-3 of the depth)")
        rel = (k.kappa / (k.d_theirs * 1e-6)).to_numpy()
        erel = (k.e_kappa / (k.d_theirs * 1e-6)).to_numpy()
        (A, eA, cA), (B, eB, cB) = K.forms(rel, erel, k.F_ours.to_numpy())
        print(f"  per bin (quadratic) kappa/d = -c/F: c {-A:+.1f} +- {eA:.1f} e-/column (chi2 {cA:.1f}); = B "
              f"{B*1e3:+.3f} +- {eB*1e3:.3f} e-3 (chi2 {cB:.1f}); dof {len(k)-1}; bin errors treated as independent")
    v = L.our_visit("WASP-39b_SOSS", "order1")
    with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order1/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rld, rlo = h["exotic-ld_quad"][()].astype(float), h["wave_low"][()].astype(float)
    kld = rld[[int(np.argmin(np.abs(rlo - a))) for a in v["lo"]]]
    co = W.carter_orbit(v["orbit"]["t0"])
    t, wl, fl, fe = WS.ours_box(f"{WS.EX}/secondpass/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits")
    t = t - 2400000.5 if t[0] > 2.4e6 else t
    fo, _, _ = S3.binned(t, wl, fl, fe, v["lo"], v["hi"])
    with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h:
        f2, e2 = h["flux_order_1"][()], h["flux_err_order_1"][()]
        w2 = 0.5 * (h["wavelength_lower_order_1"][0] + h["wavelength_upper_order_1"][0])
    ft, _, _ = S3.binned(t, w2, f2, e2, v["lo"], v["hi"])
    s = pd.read_csv(f"{OUT}/w39_soss.csv")
    bo = np.array([S3.clip5(x) for x in fo]).any(0)
    bt = np.array([S3.clip5(x) for x in ft]).any(0)
    g = np.logical_not(bo) & np.logical_not(bt)
    dW = np.average(s.d_ers, weights=1 / s.e_kappa_ppm**2) * 1e-6
    tr = K.transit(t, co, np.average(kld, axis=0, weights=np.nansum(ft, axis=1)), dW)
    for quad in (False, True):
        kw, ek, _ = K.kappa(t, np.nansum(fo, 0) / np.nansum(ft, 0), tr, g, quad=quad)
        print(f"WASP-39b SOSS o1 white, {'quadratic' if quad else 'linear'} baseline: ours - ERS box {kw*1e6:+.1f} +- "
              f"{ek*1e6:.1f} ppm ({kw/dW*1e3:+.2f} e-3 of the depth)")


if __name__ == "__main__":
    main()
