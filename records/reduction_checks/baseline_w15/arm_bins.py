"""Per-bin depth of each arm minus the published one, from the recipe of lsq_depths.py.

usage: arm_bins.py RUN DET ARM [ARM ...]
"""

import pathlib, sys, runpy
import numpy as np

sys.argv, args = [sys.argv[0], sys.argv[1], "R100"], sys.argv
ns = runpy.run_path(
    str(pathlib.Path(__file__).resolve().parents[3] / "records/reduction_checks/baseline_w15/lsq_depths.py")
)
import xarray as xr

run, det = pathlib.Path(args[1]), args[2]
time, limb, pub_fit = ns["fitted_published"][det]
depth, rows = ns["depth"], ns["rows"]
err = 0.5 * (ns["err_lo"] + ns["err_hi"])[rows[det]]
cols = {}
for arm in args[3:]:
    f = sorted((run / det / f"Stage4_{arm}_R100").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)[-1]
    with xr.open_dataset(f, engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        wave = ds["wave_mid"].to_numpy()
    cols[arm] = (ns["depths"](det, time, flux, limb) - depth[rows[det]]) / err
print("wave   " + "  ".join(f"{a:>9s}" for a in cols) + "   (difference from published, in published errors)")
for i, w in enumerate(wave):
    print(f"{w:.4f} " + "  ".join(f"{cols[a][i]:9.2f}" for a in cols))
