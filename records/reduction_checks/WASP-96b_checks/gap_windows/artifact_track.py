"""Does the paper's pre-ingress deficit follow the detector reset artifact? Per group of columns (binned by trace row
ypos), the ratio paper/E (both per detector column; E = our exoTEDRF-like reduction from raw), normalised to
integrations 0-25, is averaged in 2-integration bins; the integration of its minimum over 26-62 is compared with the
integration at which exoTEDRF's mask_reset_artifact rows [m-(jj+2), m-jj) (m 62 NRS1 / 58 NRS2, jj = int+1) cover the
trace centre row.  Also E/ours-archive (mast rateints box) to see whether the artifact adds flux in our curves, and
the deficit in the last 12 integrations per column group.  usage: artifact_track.py DET"""
import glob, sys
import numpy as np
from astropy.io import fits
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz"); E = dat["spec"]; ypos = dat["ypos"]
h = fits.open(P + f"/scratch/par/w96_offsets/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
pw, pf = h[1].data, h[3].data
n = E.shape[0]
mE = np.median(E, 0); mP = np.nanmedian(pf, 0)
good = np.isfinite(pw) & (mP > 0) & (mE > 0.2 * np.nanpercentile(mE, 95))
cols = np.where(good)[0]
cc = np.corrcoef(mE[cols], mP[cols])[0, 1]
print(f"{DET}: {len(cols)} columns; median-spectrum correlation paper vs E by detector column {cc:.4f}; flux ratio median {np.median(mP[cols] / mE[cols]):.4f}")
m = 62 if DET == "nrs1" else 58
ybins = np.arange(np.floor(ypos[cols].min()), np.ceil(ypos[cols].max()) + 1, 2.0)
print(" trace rows  ncol  predicted-int(artifact on centre)  observed-min-int  min-ratio(ppm)  | E/mast-like bump: n/a | last12 paper/E (ppm)")
for a, b in zip(ybins[:-1], ybins[1:]):
    sel = cols[(ypos[cols] >= a) & (ypos[cols] < b)]
    if len(sel) < 20:
        continue
    r = np.nansum(pf[:, sel], 1) / E[:, sel].sum(1)
    r = (r / np.median(r[:26]) - 1) * 1e6
    yc = ypos[sel].mean()
    # artifact rows [m-jj-2, m-jj) contain row floor(yc): jj in (m-2-yc, m-yc]
    pred = m - yc - 1.5 - 1  # centre of window, minus 1 for 0-based integration index
    rb = np.array([r[i:i + 2].mean() for i in range(26, 62, 2)])
    imin = 26 + 2 * int(np.argmin(rb))
    print(f"  {a:4.0f}-{b:4.0f}   {len(sel):4d}   {pred:6.1f}   {imin:4d}-{imin + 1:<4d}   {rb.min():+7.0f}   | {r[140:].mean():+6.0f}")
