"""Reproduce each MIRI visit's current offset from production products; write per-bin arrays and outlier checks."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/frozen/code/reduction_pipeline")
import compare as C  # noqa: E402

OUT = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/miri")
TARGETS = ["HAT-P-12b_MIRI_LRS", "WASP-107b_MIRI_LRS", "HD209458b_MIRI_LRS", "WASP-39b_MIRI_LRS", "WASP-80b_MIRI_LRS"]


def bins(target, pub_file=None):
    det = "mirimage"
    s = C.load_settings(target, det)
    pf = pub_file or s["pub_file"]
    topdir = C.topdir_of(target)
    g = C.group_bar(topdir, det, pf, s["nwalkers"], s["nsteps"] - s["nburn"], s["fit_band_um"])
    ours = C.fitted_rp(topdir, det, "pub", s["nwalkers"], s["nsteps"] - s["nburn"])
    ours = ours[C.in_fit_band(s["fit_band_um"], ours["wave_low"].to_numpy(), ours["wave_hig"].to_numpy())].reset_index(drop=True)
    pub = pd.read_csv(pf)
    idx = [int(np.flatnonzero((np.abs(pub["wave_low"] - lo) < C.EDGE_TOL_UM) & (np.abs(pub["wave_hig"] - hi) < C.EDGE_TOL_UM))[0])
           for lo, hi in zip(ours["wave_low"], ours["wave_hig"])]
    pub = pub.loc[idx].reset_index(drop=True)
    rp_pub = pub["rp/rs"].to_numpy()
    d_pub = rp_pub**2
    e_pub = rp_pub * (pub["rp/rs_err_low"].to_numpy() + pub["rp/rs_err_hih"].to_numpy())
    rp = ours["rp"].to_numpy()
    d = rp**2
    e = rp * (ours["err_lo"].to_numpy() + ours["err_hi"].to_numpy())
    df = pd.DataFrame(dict(ch=ours["ch"] if "ch" in ours else np.arange(len(rp)), wave=0.5 * (ours["wave_low"] + ours["wave_hig"]),
                           wave_low=ours["wave_low"], wave_hig=ours["wave_hig"], d_ours=d, e_ours=e, d_pub=d_pub, e_pub=e_pub))
    df["diff_ppm"] = (df.d_ours - df.d_pub) * C.PPM
    df["w"] = 1 / (df.e_ours**2 + df.e_pub**2)
    return g, df, pf


def wmean(x, w):
    return float(np.sum(w * x) / np.sum(w))


if __name__ == "__main__":
    rows = []
    for t in TARGETS:
        g, df, pf = bins(t)
        df.to_csv(OUT / f"base_{t}.csv", index=False)
        off = wmean(df.diff_ppm, df.w)
        r = (df.diff_ppm - off) / (np.sqrt(1 / df.w) * C.PPM)
        top = np.argsort(-np.abs(r.to_numpy()))[:3]
        keep = np.setdiff1d(np.arange(len(df)), top)
        rows.append(dict(target=t, ref=pf, n=len(df), offset_group_bar=round(g["offset_ppm"], 1), offset_here=round(off, 1),
                         median_diff=round(float(np.median(df.diff_ppm)), 1), unweighted_mean=round(float(df.diff_ppm.mean()), 1),
                         offset_drop3=round(wmean(df.diff_ppm.to_numpy()[keep], df.w.to_numpy()[keep]), 1),
                         dropped_waves=[round(float(x), 2) for x in df.wave.to_numpy()[top]],
                         ratio_ours_pub_depth=round(float(np.median(df.d_ours / df.d_pub)), 5)))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "base_summary.csv", index=False)
