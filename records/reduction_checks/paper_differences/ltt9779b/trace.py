"""Slope of our LTT 9779b G395H depths against Stamer et al. 2026: their orbit and limb darkening on our light curves.

Usage: trace.py LD_DATA_DIR   (Eureka! Python; the directory takes ExoTiC-LD's Stagger files, downloaded on first use)
Paper (sec. 2.2): Stagger limb darkening from ExoTiC-LD at the star of Jenkins et al. 2020, a/R* 3.8011, i 76.0248 deg.
"""

import sys

import numpy as np

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
# the driver that made this visit: imported first, so lib.py does not take its older copy
ROOT = sys.argv[2] if len(sys.argv) > 2 else f"{PAPER}/scratch/frozen/f0a2c57d"
sys.path.insert(0, f"{ROOT}/code/reduction_pipeline")
import compare  # noqa: E402, F401
import least_squares_fit  # noqa: E402, F401
import reduce  # noqa: E402, F401

sys.path.insert(0, f"{PAPER}/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L  # noqa: E402
from exotic_ld import StellarLimbDarkening  # noqa: E402
from score import line, score  # noqa: E402

TARGET = "LTT9779b"
STAR = {"M_H": 0.27, "Teff": 5443, "logg": 4.35}
MODE = "JWST_NIRSpec_G395H"
for det in sys.argv[3:] or ("nrs1", "nrs2"):
    v = L.our_visit(TARGET, det)
    curves = (v["time"], v["flux"], v["err"], v["mask"])
    paper_orbit = dict(v["orbit"], a=3.8011, inc=76.0248)
    print(det, "as the driver:", line(score(TARGET, det, v["lo"], v["hi"], v["d_emcee"], v["e_ours"])))
    lds = {"our MPS-ATLAS set 1": v["ld"]}
    for grid, how in (("stagger", "nearest"), ("stagger", "trilinear"), ("mps1", "trilinear")):
        try:
            star = StellarLimbDarkening(**STAR, ld_model=grid, ld_data_path=sys.argv[1], interpolate_type=how, verbose=1)
            u = [star.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], MODE, mu_min=0.1) for a, b in zip(v["lo"], v["hi"])]
        except Exception as error:  # a grid without the node: say so and go on
            print(det, grid, how, "not made:", error)
            continue
        lds[f"{grid} {how}"] = np.array(u)
    for name, ld in lds.items():
        print(f"{det} {name}: median u1 {np.median(ld[:, 0]):.4f} u2 {np.median(ld[:, 1]):.4f}")
        for label, orbit in (("our orbit", v["orbit"]), ("their orbit", paper_orbit)):
            d, e, *_ = L.fit_all(*curves, orbit, ld, steps=v["steps"])
            print(f"  {label:12s}", line(score(TARGET, det, v["lo"], v["hi"], d, e)), flush=True)
    d, e, u, _ = L.fit_all(*curves, v["orbit"], None, steps=v["steps"])
    print(f"{det} free limb darkening, our orbit:", line(score(TARGET, det, v["lo"], v["hi"], d, e)), flush=True)
