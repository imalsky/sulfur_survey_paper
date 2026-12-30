"""Which binned clip reproduces the points the published light curves mask? usage: mask_rule.py RUN DET ARM"""

import pathlib
import sys

import h5py
import numpy as np
import xarray as xr
from astropy.convolution import Box1DKernel, convolve
from astropy.stats import sigma_clip

run, det, arm = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
REC = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"


def clip_outliers(data, mask, sigma, box_width, maxiters=10):
    """Return the outlier mask of a binned clip: points beyond sigma from a box-smoothed curve, repeated."""
    data = np.ma.masked_where(mask, np.ma.masked_invalid(np.ma.copy(data)))
    kernel = Box1DKernel(box_width)
    outliers = np.zeros(data.shape, dtype=bool)
    new_clipped, i = True, 0
    while i < maxiters and new_clipped:
        i += 1
        smoothed = convolve(data, kernel, boundary="fill", fill_value=np.ma.median(data))
        new = np.ma.getmaskarray(sigma_clip(data - smoothed, sigma=sigma, maxiters=maxiters, cenfunc=np.ma.median))
        if np.all(new == outliers):
            new_clipped = False
        else:
            outliers = new
            data = np.ma.masked_where(outliers, data)
    return outliers


with h5py.File(REC / "light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5") as h:
    D = det.upper()
    fp, time = h[f"{D}_light_curves"][:], h[f"{D}_time"][:]
pub = np.logical_not(fp > 0)
whole = pub.all(axis=0)
print(
    f"{det}: published masks {pub.sum()} points; "
    f"{whole.sum()} integrations are masked in every bin (time is NaN at {np.isnan(time).sum()});"
    f" outside those: {pub[:, np.logical_not(whole)].sum()} points, "
    f"{pub[:, :520][:, np.logical_not(whole[:520])].sum()} in segments 1-2 and "
    f"{pub[:, 520:][:, np.logical_not(whole[520:])].sum()} in segment 3"
)
print("  whole integrations masked:", np.flatnonzero(whole).tolist())
f = sorted((run / det / f"Stage3_{arm}").glob("S3_*/ap*/*SpecData.h5"), key=lambda p: p.stat().st_mtime)[-1]
with xr.open_dataset(f, engine="h5netcdf") as ds:
    wave = ds["wave_1d"].to_numpy()
    optmask = ds["optmask"].to_numpy().astype(bool)
    opt = np.ma.masked_where(optmask, ds["optspec"].to_numpy())
lo, hi = np.loadtxt(run / det / "bins_R100.txt", unpack=True)
lcs = np.ma.array([np.ma.mean(opt[:, (wave >= a) & (wave < b)], axis=1) for a, b in zip(lo, hi)])
keep = np.logical_not(whole)
for sigma, box in ((5, 5), (5, 20), (4, 5), (3.5, 5), (3, 5), (3, 20), (2.5, 5)):
    ours = np.array([clip_outliers(lc.data, np.ma.getmaskarray(lc), sigma, box) for lc in lcs])
    both = (ours & pub)[:, keep].sum()
    print(
        f"  sigma {sigma:3.1f} box {box:2d}: we mask {ours[:, keep].sum():4d} "
        f"({ours[:, :520][:, keep[:520]].sum():3d} + {ours[:, 520:][:, keep[520:]].sum():3d});"
        f" in common with published {both:4d}; only ours {(ours & np.logical_not(pub))[:, keep].sum():4d}; "
        f"only published {(pub & np.logical_not(ours))[:, keep].sum():4d}"
    )
