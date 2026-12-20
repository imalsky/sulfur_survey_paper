"""Step 1: quadratic limb-darkening coefficients on our 65 NRS2 published-grid bins from the grids the paper names.

usage: s1_ld.py   (writes logs/ld_coeffs.csv, logs/s1_ld.log)

ExoTiC-LD 3.2.1, plain (no band repairs), mu_min 0.1, the G395H throughput:
  mps2_node:  MPS-ATLAS set 2 at the node the paper names (Teff 5980 -> 6000 K, log g 4.5, [M/H] 0.0, 'nearest'),
              Ashtari et al. 2026 Sec. 2.4 (Eureka!) and Sec. 2.2.2 (FIREFLy, MPS-ATLAS set 2)
  stagger_node: Stagger at the same node, Sec. 2.2.3 (Tswift)
  mps1_node:  MPS-ATLAS set 1 at the same node (separates set 1 vs set 2 from node vs interpolated)
  mps1_interp: MPS-ATLAS set 1 interpolated to targets.toml (5980 K, 4.359, 0.13), trilinear: our grid, plain
The grids live in exotic_ld_data/ beside this script (MPS2 downloaded from ExoTiC-LD's server; the others are
copies of the nodes in data/reduction_reference_files/exotic_ld_data). The production coefficients (with the
driver's band repairs) are in the Stage 4 file and are written alongside as 'ours_stage4'.
"""

import sys

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

DATA = str(fl.HERE / "exotic_ld_data")
MODE = "JWST_NIRSpec_G395H"
lc = fl.load()
lo, hi = lc["wave_low"], lc["wave_hi"]
cases = {
    "mps2_node": ("mps2", 0.0, 5980, 4.5, "nearest"),
    "stagger_node": ("stagger", 0.0, 5980, 4.5, "nearest"),
    "mps1_node": ("mps1", 0.0, 5980, 4.5, "nearest"),
    "mps1_interp": ("mps1", 0.13, 5980, 4.359, "trilinear"),
}
out = {
    "ch": np.arange(len(lo)),
    "wave_low": lo,
    "wave_hi": hi,
    "ours_stage4_u1": lc["ld_quad"][:, 0],
    "ours_stage4_u2": lc["ld_quad"][:, 1],
}
band = [lo.min() * 1e4, hi.max() * 1e4]
log = open(fl.HERE / "logs" / "s1_ld.log", "w")
for name, (grid, mh, teff, logg, interp) in cases.items():
    sld = StellarLimbDarkening(
        M_H=mh,
        Teff=teff,
        logg=logg,
        ld_model=grid,
        ld_data_path=DATA,
        interpolate_type=interp,
        ld_data_version="",
        verbose=1,
    )
    u = np.array([sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], MODE, mu_min=0.1) for a, b in zip(lo, hi)])
    uw = sld.compute_quadratic_ld_coeffs(band, MODE, mu_min=0.1)
    out[f"{name}_u1"], out[f"{name}_u2"] = u[:, 0], u[:, 1]
    msg = (
        f"{name}: u1 {u[0, 0]:.4f}..{u[-1, 0]:.4f}, u2 {u[0, 1]:.4f}..{u[-1, 1]:.4f}; white band "
        f"{band[0]:.0f}-{band[1]:.0f} A: {uw[0]:.4f} {uw[1]:.4f}"
    )
    print(msg)
    print(msg, file=log)
df = pd.DataFrame(out)
df.to_csv(fl.HERE / "logs" / "ld_coeffs.csv", index=False)
for name in cases:
    d1 = df[f"{name}_u1"] - df.ours_stage4_u1
    d2 = df[f"{name}_u2"] - df.ours_stage4_u2
    msg = f"{name} minus ours_stage4: u1 mean {d1.mean():+.4f} (max {d1.abs().max():.4f}), u2 mean {d2.mean():+.4f}"
    print(msg)
    print(msg, file=log)
log.close()
