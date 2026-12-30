"""SOSS SUBSTRIP256: the CRDS flat (jwst_niriss_flat_0275) in the background-scaling regions and along the order-1
box (35 rows about our centroids), and the background model M summed in the box with and without 1/flat."""
import numpy as np, pandas as pd
from astropy.io import fits
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
f = fits.getdata("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_flat_0275.fits", 1)
print("flat full shape", f.shape)
f = f[1792:2048, :]  # SUBSTRIP256 rows (log: ystart=1792)
M = np.load(f"{P}/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
cen = pd.read_csv(f"{P}/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/pipeline_outputs_directory/Stage2/jw01366001001_04101_00001_nis_centroids.csv", comment="#")
def reg(a, r0, r1, c0, c1): return np.nanmedian(a[r0:r1, c0:c1])
print(f"flat median: exoTEDRF region rows230-250 cols350-550 {reg(f,230,250,350,550):.4f}; ERS rows210-250 cols300-500 {reg(f,210,250,300,500):.4f}")
y = cen["ypos o1"].to_numpy(); rows = np.arange(256)[:, None]
box = np.abs(rows - y[None, :]) <= 17
for lo, hi in ((4, 700), (700, 1200), (1200, 1700), (1700, 2044)):
    b = box[:, lo:hi]
    ff, mm = f[:, lo:hi][b], M[:, lo:hi][b]
    print(f"cols {lo}-{hi}: flat in box median {np.nanmedian(ff):.4f}; sum(M/flat)/sum(M) in box {np.nansum(mm/ff)/np.nansum(mm):.4f}")
