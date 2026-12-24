"""WASP-39b SOSS order 1: share of the 35-pixel box that is extra light, per column, against the depth it takes away."""
import csv
from pathlib import Path
import numpy as np
from astropy.io import fits
T = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS")
S2 = T / "exotedrf/firstpass/pipeline_outputs_directory/Stage2"
im = fits.getdata(S2 / "jw01366001001_04101_00001_nis_deepframe.fits", 1).astype(float) - np.load(T / "exotedrf/field_stars.npz", allow_pickle=True)["image"]
cen = np.genfromtxt(S2 / "jw01366001001_04101_00001_nis_centroids.csv", delimiter=",", comments="#", skip_header=4)
f = fits.open(T / "exotedrf/secondpass/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits")
w = 0.5 * (f[1].data[0] + f[2].data[0]); y1 = np.interp(np.arange(2048), cen[:, 0], cen[:, 1])
u = np.arange(-17, 18); P = np.array([np.interp(u + y1[c], np.arange(256), im[:, c]) for c in range(1800, 1990)])
N = P / P[:, u >= 1].sum(1)[:, None]                 # scaled by the half of the trace the light does not reach
x = np.arange(1800, 1990); side = ((x > 1835) & (x < 1868)) | ((x > 1922) & (x < 1950))
base = np.array([np.polyval(np.polyfit(x[side] - 1895, N[side, i], 1), x - 1895) for i in range(u.size)]).T
low = u <= 0; share = (N - base)[:, low].sum(1) / base.sum(1)
print("scatter of the share in the side columns: %.3f %%" % (100 * share[side].std()))
rows = list(csv.DictReader(open(T / "spectrum/SOSS_ORDER1_R100.csv")))
D = {float(r["wave"]): (float(r["wave_low"]), float(r["wave_hig"]), float(r["rp/rs"])**2 * 1e6, 2 * float(r["rp/rs"]) * float(r["rp/rs_err_low"]) * 1e6) for r in rows if 0.94 < float(r["wave"]) < 1.03}
clean = [v for k, v in D.items() if k < 0.965 or k > 1.0]; m = np.average([v[2] for v in clean], weights=[1 / v[3]**2 for v in clean]); print("mean depth beside: %.0f ppm" % m)
for k, (a, b, d, e) in D.items():
    j = (w[x] >= a) & (w[x] < b); q = share[j].mean()
    print(f"{k:.4f} um: extra light {100*q:+.2f} % of the box, predicted {-m*q/(1+q):+5.0f} ppm, seen {d-m:+5.0f} +- {e:.0f}")
