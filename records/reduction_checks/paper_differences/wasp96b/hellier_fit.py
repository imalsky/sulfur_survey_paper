"""hellier_fit.py: our Eureka! pub light curves (mask none) fitted per R300 bin as the paper's Eureka! Stage 5
(batman, linear in time, Stagger 4-parameter LD fixed; 2604.05049.txt:549-550), with the orbit of Table 1
(a/R* 8.989022994, i 85.34301656) or of Hellier et al. 2014 (a = 0.0453 AU, R* = 1.05 Rsun -> a/R* 9.277,
i 85.6; the paper cites Hellier 2014 for the star in the same sentence). Compared with the figure's Eureka! points."""
import glob
import sys

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages")
from exotic_ld import StellarLimbDarkening  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
PER, T0 = 3.425256402, 60532.28316
ORBS = {"table1": (8.989022994, 85.34301656), "hellier14": (0.0453 * 215.032 / 1.05, 85.6)}
sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=P + "/data/reduction_reference_files/exotic_ld_data",
                           verbose=0, M_H=0.14, Teff=5500, logg=4.42)
fig = pd.read_csv(P + "/records/reduction_checks/WASP-96b_checks/published_eureka_R300_from_figure.csv")
for det in ("nrs1", "nrs2"):
    with h5py.File(glob.glob(f"{P}/data/inhouse_reductions/WASP-96b/{det}/Stage4_pub/*/*/S4_*LCData.h5")[0]) as f:
        t = f["time"][:].astype("<f8")
        lc = f["data"][:].astype(float)
        lo, hi = f["wave_low"][:], f["wave_hi"][:]
    cen = 0.5 * (lo + hi)
    j = np.abs(fig.wave.values[None, :] - cen[:, None]).argmin(1)
    fe = np.where(np.abs(fig.wave.values[j] / cen - 1) < 1.3e-3, fig.depth_ppm.values[j], np.nan)
    U = [sld.compute_4_parameter_non_linear_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H") for a, b in zip(lo, hi)]
    res = {}
    for name, (a, inc) in ORBS.items():
        d = []
        for k in range(len(lo)):
            p = batman.TransitParams()
            p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = T0, PER, 0.119, a, inc, 0, 90, "nonlinear", list(U[k])
            ok_ = np.isfinite(lc[k])
            m = batman.TransitModel(p, t[ok_])
            y = lc[k][ok_] / np.median(lc[k][ok_])
            tt = t[ok_] - t.mean()

            def r(x):
                p.rp = x[0]
                return (x[1] + x[2] * tt) * m.light_curve(p) - y
            s = least_squares(r, [0.119, 1, 0], x_scale=[1e-3, 1e-4, 1e-3], xtol=1e-12, ftol=1e-12)
            d.append(s.x[0] ** 2 * 1e6)
        d = np.array(d)
        res[name] = d
        r_ = fe - d
        ok = np.isfinite(r_)
        A = np.vstack([np.ones(ok.sum()), cen[ok] - cen[ok].mean()]).T
        c = np.linalg.lstsq(A, r_[ok], rcond=None)[0]
        print(f"{det} {name:9s} a/R* {a:.3f} i {inc:.3f} | figEureka - ours: mean {r_[ok].mean():+7.1f} "
              f"(se {r_[ok].std(ddof=1) / np.sqrt(ok.sum()):4.1f}), slope {c[1]:+6.1f} ppm/um, sd {np.std(r_[ok] - A @ c):5.1f}")
    pat = res["hellier14"] - res["table1"]
    r1 = fe - res["table1"]
    ok = np.isfinite(r1)
    print(f"{det} corr(figEureka - ours[table1], hellier14 - table1 pattern) {np.corrcoef(r1[ok] - r1[ok].mean(), pat[ok])[0, 1]:+.2f}"
          f" (n {ok.sum()}; expected about +{np.std(pat[ok]) / np.std(r1[ok]):.2f} if the paper used Hellier, 0 if Table 1)")
    np.savez(f"out/hellier_fit_{det}.npz", cen=cen, fe=fe, **res)
    print(f"{det} shift hellier14 - table1: mean {np.mean(res['hellier14'] - res['table1']):+.1f}, "
          f"sd over bins {np.std(res['hellier14'] - res['table1']):.1f}")
