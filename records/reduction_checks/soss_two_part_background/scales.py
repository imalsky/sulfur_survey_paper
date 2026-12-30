"""Scales either side of the step and the background left under the order-1 and order-2 boxes by one scale. usage: scales.py VISIT..."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
A = Path(__file__).resolve().parent
R = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions")
M256 = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
def scale(fr, m, y0, y1, x0, x1):
    q = fr[y0:y1, x0:x1] / m[y0:y1, x0:x1]
    a, b = np.nanpercentile(q, [25, 50])
    return np.nanmedian(q[(q > a) & (q < b)]), np.nanpercentile(q, 10)
for v in sys.argv[1:]:
    fr = np.load(A / "static" / f"{v}_raw.npy")
    sub96 = fr.shape[0] == 96
    m = M256[10:106] if sub96 else M256
    step = np.argmax(np.gradient(m, axis=1)[:, 10:-10], axis=1) + 6
    boxes = {"pre default": (5, 21, 5, 401), "pre x200-600 y5-21": (5, 21, 200, 600), "post x720-760 y5-15": (5, 15, 720, 760), "post x760-850 y5-15": (5, 15, 760, 850)} if sub96 else {
        "pre default 350-550": (230, 250, 350, 550), "pre 560-660": (235, 250, 560, 660), "post default 715-750": (235, 250, 715, 750), "post Louie 750-850": (210, 250, 750, 850),
        "post FT25 793-897": (227, 250, 793, 897), "post 1000-1200": (235, 250, 1000, 1200), "post 1200-1500": (235, 250, 1200, 1500)}
    s = {k: scale(fr, m, *b) for k, b in boxes.items()}
    print(v, "; ".join(f"{k}: {a:.4f} (p10 {b:.4f})" for k, (a, b) in s.items()))
    if sub96:
        continue
    # step height itself: difference of adjacent columns across the step, robust to the smooth starlight under it
    rows = np.arange(225, 250)
    hh, mm = [], []
    for j in rows:
        a, b = step[j] - 25, step[j] - 5
        c, d = step[j] + 30, step[j] + 50
        hh.append(np.nanmedian(fr[j, c:d]) - np.nanmedian(fr[j, a:b])); mm.append(np.median(m[j, c:d]) - np.median(m[j, a:b]))
    print("   scale from the step height alone (rows 225-249): %.3f +- %.3f" % (np.median(np.array(hh) / mm), np.std(np.array(hh) / mm) / 5))
    cen = pd.read_csv(next((R / f"{v}_SOSS/exotedrf/firstpass/pipeline_outputs_directory/Stage2").glob("*centroids.csv")), comment="#")
    x3 = fits.open(next((R / f"{v}_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3").glob("*fullres.fits")))
    s1, s2 = s["pre default 350-550"][0], s["post default 715-750"][0]
    yy = np.arange(256)[:, None]
    out = pd.DataFrame({"x": np.arange(2048)})
    for o, k in ((1, 1), (2, 5)):
        wl = np.nanmedian(0.5 * (x3[k].data + x3[k + 1].data), 0); f = np.nanmedian(x3[k + 2].data[1:60], 0)
        y = cen[f"ypos o{o}"].to_numpy(); y = np.interp(np.arange(2048), cen["xpos"], y)
        box = np.abs(yy - y) <= 17.5
        post = np.arange(2048)[None, :] >= step[:, None]
        left = np.where(box & post, m * (s2 - s1), 0).sum(0)
        out[f"wl{o}"], out[f"flux{o}"], out[f"bg{o}"], out[f"left{o}"] = wl, f, np.where(box, m, 0).sum(0) * s1, left
    out.to_csv(A / "static" / f"{v}_left.csv", index=False)
    for lo, hi in ((0.65, 0.75), (0.75, 0.85)):
        q = (out.wl2 > lo) & (out.wl2 < hi); print(f"   o2 {lo}-{hi} um: background/flux {np.nanmedian((out.bg2/out.flux2)[q]):.4f}, left by one scale/flux {np.nanmedian((out.left2/out.flux2)[q])*1e4:.1f}e-4")
    for lo, hi in ((0.85, 1.0), (1.0, 1.3), (1.3, 1.6), (1.6, 1.9), (1.9, 2.1), (2.1, 2.4), (2.4, 2.8)):
        q = (out.wl1 > lo) & (out.wl1 < hi); print(f"   o1 {lo}-{hi} um: background/flux {np.nanmedian((out.bg1/out.flux1)[q]):.4f}, left by one scale/flux {np.nanmedian((out.left1/out.flux1)[q])*1e4:.1f}e-4")
