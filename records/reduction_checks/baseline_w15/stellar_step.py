"""How far do the survey's stellar parameters for WASP-15b move the depths, against the baseline's?

usage: stellar_step.py DRIVER_TARGET_DIR BASE_RUN_DIR
The driver takes the limb darkening at the survey catalogue's 6300 K, log g 4.35, [Fe/H] -0.17; the published control
files give 6371 K, 4.1811, -0.17. Each bin of the driver's light curves on the published bins is fitted by least
squares with the recipe of lsq_depths.py, once with each set of ExoTiC-LD coefficients; the change is ours minus
the baseline's, in the published bin errors.
"""

import pathlib
import sys

import batman
import h5py
import numpy as np
import xarray as xr
from scipy.optimize import least_squares

driver, base = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
PERIOD = 3.7520997  # days, as in the record's parameter files
ORBIT = {"nrs1": (7.5263, 86.1373, 60336.166398), "nrs2": (7.5453, 86.2172, 60336.166484)}  # a/R*, deg, BMJD_TDB
PPM = 1e6

centre, _, _, err_lo, err_hi = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    unpack=True,
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
error = 0.5 * (err_lo + err_hi)


def depth(det: str, t: np.ndarray, y: np.ndarray, u1: float, u2: float) -> float:
    """Return the depth of a least-squares batman fit of light curve y at times t, with fixed limb darkening u1, u2."""
    a, inc, t0 = ORBIT[det]

    def resid(p):
        q = batman.TransitParams()
        q.rp, q.a, q.inc, q.t0, q.per, q.ecc, q.w, q.limb_dark = p[0], a, inc, t0, PERIOD, 0.0, 90.0, "quadratic"
        q.u = [u1, u2]
        return batman.TransitModel(q, t).light_curve(q) * (p[1] + p[2] * (t - t.mean())) - y

    return least_squares(resid, [0.0935, 1.004, 0.0], x_scale=[1e-3, 1e-3, 1e-3]).x[0] ** 2


def newest(folder: pathlib.Path) -> pathlib.Path:
    """Return the newest Stage 4 light-curve file under folder."""
    return sorted(folder.glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)[-1]


with h5py.File(RECORD / "light_curves_and_models" / "Eureka_r1" / "Eureka_WASP-15_R100_lightcurves.h5") as h:
    times = {det: np.array(h[f"{det.upper()}_time"]) for det in ORBIT}
for det in ORBIT:
    index, good = np.arange(times[det].size), np.isfinite(times[det])
    time = np.interp(index, index[good], times[det][good])
    with xr.open_dataset(newest(driver / det / "Stage4_pub"), engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        ours, low = ds["exotic-ld_quad"].to_numpy(), ds["wave_low"].to_numpy()
    with h5py.File(newest(base / det / "Stage4_shipped_R100")) as f:
        theirs, low_base = np.array(f["exotic-ld_quad"]), np.array(f["wave_low"])
    n = min(len(low), len(low_base))
    if not np.allclose(low[:n], low_base[:n], atol=2e-4):
        raise ValueError(f"{det}: the driver's bins and the base's differ: {low[:3]} against {low_base[:3]}")
    diff = []
    for lc, mine, base_ld in zip(flux[:n], ours[:n], theirs[:n]):
        ok = np.isfinite(lc) & (lc > 0)
        t, y = time[ok], lc[ok] / np.median(lc[ok])
        diff.append(depth(det, t, y, *mine) - depth(det, t, y, *base_ld))
    diff, err = np.array(diff), error[rows[det]][:n]
    worst = int(np.argmax(np.abs(diff / err)))
    slope = np.polyfit(centre[rows[det]][:n], diff, 1)[0]
    print(
        f"{det} ({n} bins): u1 ours - baseline median {np.median(ours[:n, 0] - theirs[:n, 0]):+.4f}, u2 "
        f"{np.median(ours[:n, 1] - theirs[:n, 1]):+.4f}; depth ours - baseline: mean {diff.mean() * PPM:+.1f} ppm, "
        f"scatter {diff.std() * PPM:.1f} ppm, largest {diff[worst] * PPM:+.1f} ppm ({diff[worst] / err[worst]:+.2f} "
        f"errors, {centre[rows[det]][worst]:.3f} um), slope {slope * PPM:+.1f} ppm/um"
    )
