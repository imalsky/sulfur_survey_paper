"""Print the structure of the Stage 4 light-curve products of each NIRSpec detector and save the limb-darkening table.

Reads the Stage 4 `LCData` file of each detector; writes the quadratic limb-darkening coefficients to `ld_<det>.npy`.
"""

import numpy as np, glob, sys
import astraeus.xarrayIO as xrio

for det in ["nrs1", "nrs2"]:
    top = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/" + det
    f = glob.glob(top + "/Stage4/*/ap*/S4_*_LCData.h5")[0]
    lc = xrio.readXR(f)
    print(det, f.split("/")[-1], list(lc.data_vars))
    t = lc.time.values
    print(
        " n_int",
        len(t),
        " time0",
        t[0],
        " tend",
        t[-1],
        " dt(s) median",
        np.median(np.diff(t)) * 86400,
        "time units",
        lc.time.attrs,
    )
    print(" wave_low[0],wave_hi[-1]", lc.wave_low.values[0], lc.wave_hi.values[-1], "nbins", lc.data.shape)
    m = lc.mask.values
    print(" masked per bin: min/med/max", m.sum(1).min(), np.median(m.sum(1)), m.sum(1).max(), " total masked", m.sum())
    mw = lc.mask_white.values
    print(
        " white masked", mw.sum(), "nan in flux", np.isnan(lc.data.values).sum(), np.isnan(lc.flux_white.values).sum()
    )
    q = lc["exotic-ld_quad"].values
    qw = lc["exotic-ld_quad_white"].values
    print(" LD quad bin0", q[0], " last", q[-1], " white row0", qw[0], "white rows identical", np.allclose(qw, qw[0]))
    np.save(f"/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/audit/ld_{det}.npy", q)
