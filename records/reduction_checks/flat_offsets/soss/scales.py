"""Background scale factors of the WASP-39b SOSS rerun from its Stage 1 rate images (gainscalestep, before the flat):
deep stack of the baseline integrations (as exoTEDRF), ratio to the model in the ERS region (rows 210-250, cols
300-500; Feinstein et al. 2023, supreme-SPOON) by plain median, and the exoTEDRF estimator (median of the 2nd
quartile) in its default region (rows 230-250, cols 350-550), each before and after the CRDS flat. Writes scales.json
and M_over_flat.npy (the model divided by the flat: ERS subtracts before the flat field)."""
import glob, json, sys
import numpy as np
from astropy.io import fits
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss"
M = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
fl = fits.getdata("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_flat_0275.fits", 1)[1792:2048].astype(float)
files = sorted(glob.glob(f"{S}/rerun/pipeline_outputs_directory/Stage1/*gainscalestep.fits"))
cube = np.concatenate([fits.getdata(f, 1).astype(np.float32) for f in files])
dq = np.concatenate([fits.getdata(f, 3) for f in files]) if False else None
n = cube.shape[0]
b0, b1 = 191, -128  # production baseline_ints
base = np.r_[np.arange(b0), np.arange(n + b1, n)]
deep = np.nanmedian(cube[base], axis=0)
good = np.isfinite(fl) & (fl > 0)
deep_ff = np.where(good, deep / np.where(good, fl, 1), np.nan)
def q2(r):
    r = r[np.isfinite(r)]; a, b = np.percentile(r, 25), np.percentile(r, 50); return float(np.median(r[(r > a) & (r < b)]))
def med(r): return float(np.nanmedian(r))
out = {"n_int": int(n)}
for tag, d in (("raw", deep), ("ff", deep_ff)):
    for reg, (r0, r1, c0, c1) in (("ers", (210, 250, 300, 500)), ("default", (230, 250, 350, 550))):
        ratio = d[r0:r1, c0:c1] / M[r0:r1, c0:c1]
        out[f"{tag}_{reg}_median"] = med(ratio); out[f"{tag}_{reg}_q2"] = q2(ratio)
print(json.dumps(out, indent=1))
json.dump(out, open(f"{S}/scales.json", "w"), indent=1)
np.save(f"{S}/M_over_flat.npy", np.where(good, M / np.where(good, fl, 1), M))
