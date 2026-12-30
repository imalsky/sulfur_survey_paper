"""Background scale either side of the step, from the raw out-of-transit median frame. usage: static.py VISIT
Rate frame: median over the out-of-transit integrations of (last group - first group) / time between them, over the CRDS flat (DN/s).
The group difference removes the bias; no 1/f, reference-pixel or linearity step (the median averages 1/f down; sky pixels are far from saturation)."""
import json, re, sys
from pathlib import Path
import numpy as np
from astropy.io import fits
v = sys.argv[1]
A = Path(__file__).resolve().parent
D = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions") / f"{v}_SOSS"
M = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
FLAT = "/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_flat_0275.fits"
b = json.loads(re.search(r"^baseline_ints\s*:\s*(\[.*\])", (D / "ecf/soss/secondpass.yaml").read_text(), re.M).group(1))
out, sat = [], None
for f in sorted((D / "uncal").glob("*_nis_uncal.fits")):
    h = fits.open(f, memmap=False)
    p = h[0].header
    if p["FILTER"] != "CLEAR":
        continue
    d = h["SCI"].data
    ng = d.shape[1]
    out.append((d[:, -1].astype(np.float32) - d[:, 0].astype(np.float32)) / ((ng - 1) * p["TGROUP"]))
    row0, ny = p["SUBSTRT2"], p["SUBSIZE2"]
r = np.concatenate(out)
n = len(r)
idx = np.r_[1:b[0], n + b[1]:n]
fr = np.nanmedian(r[idx], axis=0)
fl = fits.open(FLAT)
fd, fh = fl["SCI"].data, fl[0].header
print(v, "ints", n, "OOT", len(idx), "groups", ng, "rows", row0, ny, "flat", fd.shape)
flat = fd[row0 - 1:row0 - 1 + ny, :] if fd.shape[0] == 2048 else fd[row0 - 1793:row0 - 1793 + ny, :]
flat = np.where(flat > 0.2, flat, np.nan)
fr = fr / flat
np.save(A / "static" / f"{v}_raw.npy", fr.astype(np.float32))
