"""orbit_chroma.py: depth shift per R300 bin when a light curve made with the paper's Table 1 orbit is fitted
with a perturbed orbit (fixed), Stagger 4-parameter LD (paper Eureka! setup), the paper's time grid.
Is a uniform -110 / -128 ppm (paper Eureka! - ours) reachable by an orbit change, and how chromatic is it?"""
import glob
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages")
from exotic_ld import StellarLimbDarkening  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
PER, T0, A0, I0 = 3.425256402, 60532.28316, 8.989022994, 85.34301656
sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=P + "/data/reduction_reference_files/exotic_ld_data",
                           verbose=0, M_H=0.14, Teff=5500, logg=4.42)
for det in ("nrs1", "nrs2"):
    with h5py.File(glob.glob(f"{P}/data/inhouse_reductions/WASP-96b/{det}/Stage4_pub/*/*/S4_*LCData.h5")[0]) as f:
        t = f["time"][:].astype("<f8")
        lo, hi = f["wave_low"][:], f["wave_hi"][:]
    sel = np.linspace(0, len(lo) - 1, 6).astype(int)
    for name, da, di in (("inc-0.20", 0, -0.20), ("inc+0.20", 0, 0.20), ("a-0.10", -0.10, 0), ("a+0.10", 0.10, 0)):
        out = []
        for k in sel:
            u = sld.compute_4_parameter_non_linear_ld_coeffs([lo[k] * 1e4, hi[k] * 1e4], "JWST_NIRSpec_G395H")
            p = batman.TransitParams()
            p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = T0, PER, 0.1194, A0, I0, 0, 90, "nonlinear", list(u)
            y = batman.TransitModel(p, t).light_curve(p)
            q = batman.TransitParams()
            q.t0, q.per, q.rp, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u = T0, PER, 0.1194, A0 + da, I0 + di, 0, 90, "nonlinear", list(u)
            m = batman.TransitModel(q, t)
            tt = t - t.mean()

            def res(x):
                q.rp = x[0]
                return (x[1] + x[2] * tt) * m.light_curve(q) - y
            s = least_squares(res, [0.1194, 1, 0], xtol=1e-12, ftol=1e-12)
            out.append(s.x[0] ** 2 * 1e6 - 0.1194 ** 2 * 1e6)
        print(f"{det} {name:9s} depth shift (ppm) at {np.round(0.5 * (lo[sel] + hi[sel]), 2).tolist()}: {np.round(out, 1).tolist()}")
