"""Level of ours/published before, during and after the transit. usage: phase_levels.py RUN DET ARM [DET ARM ...]"""

import pathlib
import sys

import h5py
import numpy as np
import xarray as xr

run = pathlib.Path(sys.argv[1])
REC = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
PPM = 1e6
for det, arm in zip(sys.argv[2::2], sys.argv[3::2]):
    with h5py.File(REC / "light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5") as h:
        D = det.upper()
        fp, tm = h[f"{D}_light_curves"][:], h[f"{D}_transit_models"][:]
    fp[fp <= 0] = np.nan
    f = sorted((run / det / f"Stage4_{arm}_R100").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)[-1]
    with xr.open_dataset(f, engine="h5netcdf") as ds:
        fo = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
    idx = np.arange(fp.shape[1])
    intransit = np.flatnonzero(tm[0] < 1)
    first, last = intransit.min(), intransit.max()
    parts = {
        "before the transit": idx < first,
        "in transit": (idx >= first) & (idx <= last),
        "after, segment 2": (idx > last) & (idx < 520),
        "after, segment 3": (idx > last) & (idx >= 520),
    }
    pre = parts["before the transit"]
    print(
        f"{det} {arm}: transit covers integrations {first}-{last}; ours/published - 1, "
        "relative to the level before the transit (ppm, mean over bins +- error)"
    )
    for name, sel in parts.items():
        if sel.sum() == 0:
            print(f"  {name:20s} no integrations")
            continue
        r = fo / fp
        v = (np.nanmean(r[:, sel], axis=1) / np.nanmean(r[:, pre], axis=1) - 1) * PPM
        print(
            f"  {name:20s} {sel.sum():4d} integrations: {v.mean():7.1f} +- {v.std() / np.sqrt(v.size):4.1f}   "
            f"(by thirds of the detector: {[round(float(x.mean()), 1) for x in np.array_split(v, 3)]})"
        )
    n_ours, n_pub = np.isnan(fo[:, 520:]).sum(), np.isnan(fp[:, 520:]).sum()
    print(
        f"  points masked in segment 3: ours {n_ours}, published {n_pub}; "
        f"in segments 1-2: ours {np.isnan(fo[:, :520]).sum()}, published {np.isnan(fp[:, :520]).sum()}"
    )
