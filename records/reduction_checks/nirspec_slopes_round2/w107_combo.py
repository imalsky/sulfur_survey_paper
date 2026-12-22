"""WASP-107b G395H: Sing et al.'s stated recipe (Stagger mu_min 0 + their q offsets, their orbit [E], trim 3) combined
with unstated baseline forms (quadratic in time, position/width terms) and the spot template; least squares,
production bar errors held. Reuses records/.../g395h_slope/fitlib.py and logs/ld_coeffs.csv.
usage: w107_combo.py   (writes logs/w107_combo.log)"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl
fl.NPROC = 2
ld = pd.read_csv(fl.LOGS / "ld_coeffs.csv")
TH = fl.their_orbit()
log = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs/w107_combo.log", "w")
cases = {
    "theirs_mu00": {},
    "theirs_mu00_quad": {"quad": True},
    "theirs_mu00_quad_spot": {"quad": True, "spot": True},
    "theirs_mu00_pos": {"pos": True},
    "theirs_mu00_quad_pos": {"quad": True, "pos": True},
    "theirs_mu00_quad_pos_spot": {"quad": True, "pos": True, "spot": True},
}
for det in ("nrs2", "nrs1"):
    lc = fl.load(det); prod = fl.production(det); dp, ep = fl.reference(det, prod); w = prod.wave.to_numpy()
    s = ld[ld.det == det]; u = s[["sing_mu00_u1", "sing_mu00_u2"]].to_numpy()
    for name, c in cases.items():
        keep = fl.keep_mask(len(lc["t"]), [] if c.get("spot") else [fl.CLIP_PROD], fl.TRIM)
        spot = fl.spot_template(lc, TH) if c.get("spot") else None
        r = fl.run_case(det, u, TH, keep, quad=c.get("quad", False), pos=c.get("pos", False), spot=spot, lc=lc)
        b = fl.bar(w, r.d.to_numpy(), prod.e.to_numpy(), dp, ep)
        msg = (f"{det} {name:28s}: slope {b['slope']:+7.1f} +- {b['slope_err_scaled']:.1f} ({b['n_sigma']:.2f}), "
               f"unscaled err {b['slope_err']:.1f}, med {b['med_abs']:.3f}, chi2 {r.chi2.sum():.1f}, npar {r.k_par.sum()}")
        print(msg); print(msg, file=log, flush=True)
