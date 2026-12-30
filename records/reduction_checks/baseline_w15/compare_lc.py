"""Compare our Stage 4 light curves of WASP-15b with the published BOWIE-ALIGN Eureka! light curves, bin by bin.

usage: compare_lc.py RUN_DIR GRID ARM [ARM ...]
Both sets come from the same exposures, so they share the photon noise: a difference is a difference of the
reductions. Each light curve is divided by its mean over the integrations that both keep. Per bin the table
gives the scatter of (ours - published) in ppm and in units of the published error of one integration.
"""

import pathlib
import sys

import h5py
import numpy as np
import xarray as xr

run, grid, arms = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
PUBLISHED = (
    pathlib.Path(__file__).resolve().parents[3]
    / "records"
    / "published_spectra"
    / "raw"
    / "zenodo_14779026"
    / "light_curves_and_models"
    / "Eureka_r1"
)
PPM = 1e6
TIME_TOL_D = 1e-6  # 0.09 s: the two time axes must name the same integrations


def ours(arm: str, det: str):
    """Return time, bin centres and masked flux of the newest Stage 4 light curves of one arm and detector."""
    files = sorted((run / det / f"Stage4_{arm}_{grid}").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)
    with xr.open_dataset(files[-1], engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        return ds["time"].to_numpy(), ds["wave_mid"].to_numpy(), flux


def scatter(a: np.ndarray, b: np.ndarray, err: np.ndarray) -> tuple[float, float, int]:
    """Return the scatter of the normalised difference a - b in ppm and in units of err, and the points used."""
    ok = np.isfinite(a) & np.isfinite(b) & (b > 0)  # the published files hold 0 where a point was clipped
    d = a[ok] / a[ok].mean() - b[ok] / b[ok].mean()
    return float(d.std() * PPM), float(d.std() / np.median(err[ok] / b[ok].mean())), int(ok.sum())


print(
    f"{'arm':8s} {'det':5s} {'bins':>4s} {'ints':>5s}  rms(ours-published), ppm: median, max   "
    "in published errors: median, max   sum of bins: ppm, in errors"
)
with h5py.File(PUBLISHED / f"Eureka_WASP-15_{grid}_lightcurves.h5", "r") as pub:
    for spec in arms:  # ARM, or DET:ARM for an arm made on one detector only
        dets, arm = (("nrs1", "nrs2"), spec) if ":" not in spec else ((spec.split(":")[0],), spec.split(":")[1])
        for det in dets:
            D = det.upper()
            t_pub, w_pub = pub[f"{D}_time"][:], pub[f"{D}_wavelengths(micron)"][:]
            f_pub, e_pub = pub[f"{D}_light_curves"][:], pub[f"{D}_light_curves_err"][:]
            t, w, f = ours(arm, det)
            if w.shape != w_pub.shape or np.abs(w - w_pub).max() > 1e-4:
                raise SystemExit(f"{arm} {det}: our bins {w.shape} do not match the published bins {w_pub.shape}")
            # The published time axis is NaN at some integrations, so the two sets are matched by index.
            known = np.isfinite(t_pub)
            if t.size != t_pub.size or np.abs(t[known] - t_pub[known]).max() > TIME_TOL_D:
                raise SystemExit(f"{arm} {det}: the time axes differ ({t.size} and {t_pub.size} integrations)")
            rows = [scatter(f[i], f_pub[i], e_pub[i]) for i in range(w.size)]
            ppm, sig, n = (np.array(x) for x in zip(*rows))
            # The published white table covers the R = 400 range, which ends short of the last R = 100 bin on
            # NRS2. So the white light curves compared are the flux-weighted sums of the two sets of bins.
            weight = np.nanmedian(f, axis=1)[:, None]
            gone = np.isnan(f).any(axis=0) | (f_pub <= 0).any(axis=0)
            sum_ours = np.where(gone, np.nan, np.nansum(f, axis=0))
            sum_pub = np.where(gone, np.nan, np.sum(f_pub / np.median(f_pub, axis=1)[:, None] * weight, axis=0))
            err_sum = np.sqrt(np.sum((e_pub * weight) ** 2, axis=0)) / weight.sum() * np.nanmean(sum_pub)
            wp, ws, wn = scatter(sum_ours, sum_pub, err_sum)
            print(
                f"{arm:8s} {det:5s} {w.size:4d} {int(np.median(n)):5d}  {np.median(ppm):8.1f} {ppm.max():8.1f}"
                f"              {np.median(sig):6.3f} {sig.max():6.3f}          {wp:7.1f} {ws:6.3f} (n {wn})"
            )
