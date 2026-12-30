"""Split the NRS1 offset of the driver's WASP-15b run between its light curves and the limb-darkening rule.

usage: offset_close.py DRIVER_STAGE4_PUB BASE_STAGE4
Least squares per bin with the published orbit; u2 free (the baseline NRS1 rule) or fixed (the survey rule).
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
PERIOD, ORBIT = 3.7520997, (7.5263, 86.1373, 60336.166398)
centre, _, depth_pub, _, _ = np.loadtxt(
    RECORD / "transmission_spectra/Eureka_r1/WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat", unpack=True
)
gap = int(np.argmax(np.diff(centre)))
pub = depth_pub[: gap + 1]


def fit(t, y, u, free):
    """Return the depth of a least-squares batman fit of light curve y at times t, with u2 free or fixed."""

    def resid(p):
        q = batman.TransitParams()
        q.rp, q.a, q.inc, q.t0, q.per, q.ecc, q.w, q.limb_dark = (
            p[0],
            ORBIT[0],
            ORBIT[1],
            ORBIT[2],
            PERIOD,
            0.0,
            90.0,
            "quadratic",
        )
        q.u = [u[0], p[3] if free else u[1]]
        return batman.TransitModel(q, t).light_curve(q) * (p[1] + p[2] * (t - t.mean())) - y

    if free:
        return (
            least_squares(
                resid,
                [0.0935, 1.004, 0.0, u[1]],
                x_scale=[1e-3, 1e-3, 1e-3, 1e-2],
                bounds=([0, 0, -1, 0], [1, 2, 1, 1]),
            ).x[0]
            ** 2
        )
    return least_squares(resid, [0.0935, 1.004, 0.0], x_scale=[1e-3] * 3).x[0] ** 2


def load(folder):
    """Return flux, limb-darkening coefficients, bin edges and file name of the newest Stage 4 file under folder."""
    f = sorted(folder.glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)[-1]
    with xr.open_dataset(f, engine="h5netcdf") as ds:
        return (
            np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy()),
            ds["exotic-ld_quad"].to_numpy(),
            ds["wave_low"].to_numpy(),
            ds["wave_hi"].to_numpy(),
            str(f),
        )


with h5py.File(RECORD / "light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5") as h:
    time = np.array(h["NRS1_time"])
i, g = np.arange(time.size), np.isfinite(time)
time = np.interp(i, i[g], time[g])
dflux, dlimb, dlo, dhi, dfile = load(driver)
bflux, blimb, blo, bhi, bfile = load(base)
print("driver", dfile, dflux.shape, "\nbase  ", bfile, bflux.shape)
print("bin edges differ by at most", np.abs(dlo[: len(blo)] - blo).max(), np.abs(dhi[: len(bhi)] - bhi).max())
for label, flux, limb, free in (
    ("driver LCs, driver LD, u2 fixed", dflux, dlimb, False),
    ("driver LCs, driver LD, u2 free", dflux, dlimb, True),
    ("driver LCs, base LD, u2 free", dflux, blimb, True),
    ("base LCs, base LD, u2 free", bflux, blimb, True),
    ("base LCs, base LD, u2 fixed", bflux, blimb, False),
):
    d = []
    for lc, u in zip(flux[: pub.size], limb[: pub.size]):
        ok = np.isfinite(lc) & (lc > 0)
        d.append(fit(time[ok], lc[ok] / np.median(lc[ok]), u, free))
    diff = (np.array(d) - pub) * 1e6
    print(f"{label:34s} mean {diff.mean():+6.1f} ppm, scatter {diff.std():5.1f}")
