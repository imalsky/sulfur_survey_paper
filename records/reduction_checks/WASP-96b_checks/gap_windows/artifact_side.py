"""Which curve carries the reset artifact? Per trace-row group: E (ours from raw) and paper, each divided by a
quadratic fitted to integrations 0-62 excluding +-4 around the predicted crossing; mean residual (ppm) in the 5
integrations centred on the predicted crossing. usage: artifact_side.py DET"""
import sys
import numpy as np
from astropy.io import fits
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz"); E = dat["spec"]; ypos = dat["ypos"]
h = fits.open(P + f"/scratch/par/w96_offsets/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
pw, pf = h[1].data, h[3].data
mE = np.median(E, 0); mP = np.nanmedian(pf, 0)
cols = np.where(np.isfinite(pw) & (mP > 0) & (mE > 0.2 * np.nanpercentile(mE, 95)))[0]
m = 62 if DET == "nrs1" else 58
ii = np.arange(63)
for a in np.arange(np.floor(ypos[cols].min()), np.ceil(ypos[cols].max()), 2.0):
    sel = cols[(ypos[cols] >= a) & (ypos[cols] < a + 2)]
    if len(sel) < 100:
        continue
    pred = int(round(m - ypos[sel].mean() - 2.5))
    out = []
    for nm, f in (("E", E[:63, sel].sum(1)), ("paper", np.nansum(pf[:63, sel], 1))):
        k = np.abs(ii - pred) > 4
        c = np.polyfit(ii[k], f[k], 2)
        res = (f / np.polyval(c, ii) - 1) * 1e6
        w = np.abs(ii - pred) <= 2
        out.append(f"{nm} {res[w].mean():+6.0f} (rms elsewhere {res[k].std():4.0f})")
    print(f"{DET} rows {a:.0f}-{a + 2:.0f} ({len(sel)} cols) crossing int ~{pred}: " + " | ".join(out))
