"""The start of the visit per channel, without fits: flux and background against the out-of-transit trend.

usage: python -I early_excess.py
Out of transit (before ingress minus 10 min and after egress plus 10 min; production orbit), each channel's
normalised flux and its background (skylev, in units of that channel's median flux) get a straight line fitted to
integrations 250-ingress and egress-end (after the slow part). Printed: the mean departure from that line over
integrations 6-50, 50-100, 100-150, 150-200 and 200-250 (ppm of the flux), for the flux and for the background.
"""

import glob

import h5py
import numpy as np

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
lc = glob.glob(W + "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/Stage4_pub/*/ap5_bg11/*LCData.h5")[0]
with h5py.File(lc, "r") as f:
    t = np.asarray(f["time"][()])
    flux = np.asarray(f["data"][()], float)
    sky = np.asarray(f["skylev"][()], float)
    mask = np.asarray(f["mask"][()]).astype(bool)
    wave = np.asarray(f["wave_mid"][()])
    fw = np.asarray(f["flux_white"][()], float)
    fw[np.asarray(f["mask_white"][()]).astype(bool)] = np.nan
t0, t14 = 60102.5957151488, 2.3376 / 24
pad = 10 / 1440
oot = (t < t0 - t14 / 2 - pad) | (t > t0 + t14 / 2 + pad)
late = oot & (np.arange(len(t)) >= 250)
segs = [(6, 50), (50, 100), (100, 150), (150, 200), (200, 250)]
print("wave   " + "  ".join(f"flux{a}-{b:<4d}" for a, b in segs) + " | " + "  ".join(f"bg{a}-{b:<4d}" for a, b in segs))
rows = []
for ch in range(flux.shape[0]):
    ok = np.logical_not(mask[ch])
    med = np.median(flux[ch, ok & oot])
    y = flux[ch] / med
    b = sky[ch] / med
    out = []
    for z in (y, b):
        m = late & ok
        p = np.polyfit(t[m] - t0, z[m], 1)
        r = z - np.polyval(p, t - t0)
        out.append([np.mean(r[a:bb][ok[a:bb]]) * 1e6 for a, bb in segs])
    rows.append(out)
    print(
        f"{wave[ch]:5.2f} " + "  ".join(f"{v:10.0f}" for v in out[0]) + " | " + "  ".join(f"{v:9.0f}" for v in out[1])
    )
rows = np.array(rows)
print(
    "corr(flux departure 6-50, background departure 6-50) over channels:",
    round(np.corrcoef(rows[:, 0, 0], rows[:, 1, 0])[0, 1], 3),
)
y = fw / np.nanmedian(fw[oot])
gl = late & np.isfinite(y)
p = np.polyfit(t[gl] - t0, y[gl], 1)
r = y - np.polyval(p, t - t0)
print("white light departure (ppm):", [round(np.nanmean(r[a:b]) * 1e6) for a, b in segs])
