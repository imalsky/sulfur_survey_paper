"""Current production offsets of the NIRCam visits, per-bin differences, outlier and median checks."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/frozen/code/reduction_pipeline")
import compare as C
import reduce as R

HERE = Path(__file__).parent
TARGETS = ["WASP-80b_F322W2", "WASP-80b_F444W", "HD189733b_F322W2", "HD189733b_F444W", "GJ3470b_F322W2",
           "GJ3470b_F444W", "WASP-107b_F322W2", "WASP-107b_F444W", "HD209458b_F322W2", "HD209458b_F444W"]
out = []
for t in TARGETS:
    topdir = C.topdir_of(t)
    det = "nrcalong"
    s = C.load_settings(t, det)
    g = C.group_bar(topdir, det, s["pub_file"], s["nwalkers"], s["nsteps"] - s["nburn"], s["fit_band_um"])
    wave, d_pub, e_pub, d_off, e_ours, resid = g["_plot"]
    off = g["offset_ppm"] / 1e6
    d_ours = d_off + off
    dd = (d_ours - d_pub) * 1e6
    sig = np.hypot(e_ours, e_pub) * 1e6
    w = 1 / sig**2
    chi2 = np.sum(w * (dd - off * 1e6) ** 2) / (len(dd) - 1)
    oerr = np.sqrt(chi2 / np.sum(w))
    keep = np.abs(resid) < np.quantile(np.abs(resid), 0.9)
    off90 = np.sum(w[keep] * dd[keep]) / np.sum(w[keep])
    pd.DataFrame(dict(wave=wave, d_ours=d_ours * 1e6, e_ours=e_ours * 1e6, d_pub=d_pub * 1e6, e_pub=e_pub * 1e6,
                      diff=dd)).to_csv(HERE / f"bins_{t}.csv", index=False)
    out.append(dict(target=t, n=len(dd), offset=round(g["offset_ppm"], 2), offset_err=round(oerr, 2),
                    unweighted_mean=round(dd.mean(), 2), median=round(np.median(dd), 2),
                    offset_drop_worst10pct=round(off90, 2), pub_file=s["pub_file"]))
    print(out[-1], flush=True)
pd.DataFrame(out).to_csv(HERE / "current_offsets.csv", index=False)
