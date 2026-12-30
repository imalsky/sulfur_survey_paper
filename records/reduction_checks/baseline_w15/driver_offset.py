"""Split the constant offset of the driver's WASP-15b spectrum from the published one into its known parts.

usage: driver_offset.py DRIVER_TARGET_DIR
Each bin of the driver's light curves on the published bins is fitted by least squares (the recipe of
lsq_depths.py) with the published orbit and with the driver's own orbit (orbit.json), limb darkening as the driver
has it. Printed per detector: the mean of ours minus the published table under each orbit, and the scatter.
"""

import json
import pathlib
import sys

import batman
import h5py
import numpy as np
import xarray as xr
from scipy.optimize import least_squares

driver = pathlib.Path(sys.argv[1])
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
PERIOD = 3.7520997  # days, as in the record's parameter files
PUBLISHED = {"nrs1": (7.5263, 86.1373, 60336.166398), "nrs2": (7.5453, 86.2172, 60336.166484)}  # a/R*, deg, BMJD_TDB
PPM = 1e6

centre, _, depth_pub, _, _ = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    unpack=True,
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
own = json.loads((driver / "orbit.json").read_text())["detectors"]


def depth(orbit, t, y, u):
    """Return the depth of a least-squares batman fit of light curve y at times t, for a fixed orbit and u."""
    a, inc, t0 = orbit

    def resid(p):
        q = batman.TransitParams()
        q.rp, q.a, q.inc, q.t0, q.per, q.ecc, q.w, q.limb_dark, q.u = (
            p[0],
            a,
            inc,
            t0,
            PERIOD,
            0.0,
            90.0,
            "quadratic",
            list(u),
        )
        return batman.TransitModel(q, t).light_curve(q) * (p[1] + p[2] * (t - t.mean())) - y

    return least_squares(resid, [0.0935, 1.004, 0.0], x_scale=[1e-3, 1e-3, 1e-3]).x[0] ** 2


with h5py.File(RECORD / "light_curves_and_models" / "Eureka_r1" / "Eureka_WASP-15_R100_lightcurves.h5") as h:
    times = {det: np.array(h[f"{det.upper()}_time"]) for det in PUBLISHED}
for det in PUBLISHED:
    index, good = np.arange(times[det].size), np.isfinite(times[det])
    time = np.interp(index, index[good], times[det][good])
    file = sorted((driver / det / "Stage4_pub").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)[-1]
    with xr.open_dataset(file, engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        limb = ds["exotic-ld_quad"].to_numpy()
    mine = (own[det]["a_rs"], own[det]["inc"], own[det]["t0_bmjd"])
    n = min(len(flux), depth_pub[rows[det]].size)
    out = {"published orbit": [], "driver's orbit": []}
    for lc, u in zip(flux[:n], limb[:n]):
        ok = np.isfinite(lc) & (lc > 0)
        t, y = time[ok], lc[ok] / np.median(lc[ok])
        out["published orbit"].append(depth(PUBLISHED[det], t, y, u))
        out["driver's orbit"].append(depth(mine, t, y, u))
    print(f"{det}: driver orbit a/R* {mine[0]:.4f}, inc {mine[1]:.4f}, t0 {mine[2]:.6f} (published {PUBLISHED[det]})")
    for label, d in out.items():
        diff = (np.array(d) - depth_pub[rows[det]][:n]) * PPM
        print(f"   {label}: ours - published mean {diff.mean():+.1f} ppm, scatter {diff.std():.1f} ppm")
