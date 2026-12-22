"""Knob-free ladder: their Eureka! record (Zenodo 10779292 FinalECFs/F322W2) applied step by step on our uncal, each
step cumulative, scored against Table 3 (bar) and against the Fig. 7 Eureka! curve (box7 slope).
  S3 arm: E5_opt (their S3 ecf: bg_hw 13, spec_hw 5) and A_bg13_opt (the paper's "within 9 pixels", beatty.txt:1143)
  1 their S4 mask_columns (detector columns left out of the bins)
  2 their S4 clip_binned: sigma 4, box_width 20, maxiters 20 (astropy sigma_clip of data minus a 20-point boxcar)
  3 their LD file (Kipping q)
  4 their epf orbit (a 13.495, i 88.47, e 0.02458, omega 53.65)
  5 their clip (0, 150) [S5 manual_clip]
  6 their systematics: ypos and ywidth (production Stage 4 y and sy)
usage: s_ladder.py TAG"""
import glob
import sys
from multiprocessing import Pool

import numpy as np
import xarray as xr
from astropy.convolution import Box1DKernel, convolve
from astropy.stats import sigma_clip

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F  # noqa: E402

I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
MASKCOLS = [15, 16, 17, 31, 235, 468, 674, 808, 814, 858, 862, 1101, 1235, 1241, 1552]
EDGES = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
WM = EDGES.mean(1)
LC0 = F.load()


def binlc(s, e, wave, xs, mask_cols):
    keep = ~np.isin(xs, MASKCOLS) if mask_cols else np.ones(len(xs), bool)
    fl, el = [], []
    for lo, hi in EDGES:
        i = np.nonzero((wave >= lo) & (wave < hi) & keep)[0]
        fl.append(np.nanmean(s[:, i], axis=1))
        el.append(np.sqrt(np.nansum(e[:, i] ** 2, axis=1)) / len(i))
    return np.array(fl), np.array(el)


def clip(fl):
    out = fl.copy()
    for ch in range(len(fl)):
        sm = convolve(fl[ch], Box1DKernel(20), boundary="extend")
        m = sigma_clip(fl[ch] - sm, sigma=4, maxiters=20).mask
        out[ch][m] = np.nan
    return out


def fit_one(a):
    lc, ch, u, orbit, clips, sys_ = a
    v = F.Fitter(lc, ch, u, orbit=orbit, clips=clips, ypos=sys_, ywidth=sys_).fit()
    return v["rp"]


def main():
    tag = sys.argv[1]
    z = [np.load(f) for f in sorted(glob.glob(f"{I}/spectra/{tag}/seg*.npz"))]
    d = xr.open_dataset(glob.glob(f"{F.TOP}/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5")[0], engine="h5netcdf")
    wave, xs = d.wave_1d.values, d.x.values
    d.close()
    t = np.concatenate([a["time"] for a in z]) + 2400000.5
    assert np.max(np.abs(t - LC0["t"])) < 1e-6
    _, dp, ep = F.reference()
    e_prod = F.production()["e"].to_numpy()
    fig = np.loadtxt(f"{I}/logs/fig7_f322w2_curves.csv", delimiter=",", skiprows=1)
    x7 = fig[:, 0] - fig[:, 0].mean()
    UO, UT = LC0["ld_quad"], F.q_to_u(F.their_ld_file())
    lines = [f"{tag}: cumulative ladder; bar slope vs Table 3 (+- scaled, chi2 about line) | slope of box7(arm) - Fig.7 Eureka! / Pegasus"]
    with Pool(3) as pool:
        for arm in ("E5_opt", "A_bg13_opt", "ctrl_opt"):
            s = np.concatenate([q[arm] for q in z]); e = np.concatenate([q[arm + "e"] for q in z])
            steps = [("S3 arm only", False, False, UO, F.OURS_ORBIT, F.OUR_CLIP, False),
                     ("+ mask_columns", True, False, UO, F.OURS_ORBIT, F.OUR_CLIP, False),
                     ("+ S4 clip 4 sigma box 20", True, True, UO, F.OURS_ORBIT, F.OUR_CLIP, False),
                     ("+ their LD", True, True, UT, F.OURS_ORBIT, F.OUR_CLIP, False),
                     ("+ epf orbit", True, True, UT, F.THEIR_EPF_ORBIT, F.OUR_CLIP, False),
                     ("+ clip (0,150)", True, True, UT, F.THEIR_EPF_ORBIT, F.THEIR_CLIP, False),
                     ("+ ypos, ywidth", True, True, UT, F.THEIR_EPF_ORBIT, F.THEIR_CLIP, True)]
            for name, mc, cl, u, orb, clips, sy in steps:
                fl, el = binlc(s, e, wave, xs, mc)
                if cl:
                    fl = clip(fl)
                lc = {"t": t, "flux": fl, "err": el, "y": LC0["y"], "sy": LC0["sy"]}
                rp = np.array(pool.map(fit_one, [(lc, ch, u[ch], orb, clips, sy) for ch in range(100)]))
                dd = rp**2 * 1e6
                b = F.bar_slope(WM, dd, e_prod, dp, ep)
                sm = np.convolve(dd, np.ones(7) / 7, "valid")
                lines.append(f"{arm:11s} {name:26s} bar {b['slope']:+6.1f} +- {b['slope_err_scaled']:4.1f} chi2 {b['chi2dof'] * 98:5.1f} | "
                             f"f7Eur {np.polyfit(x7, sm - fig[:, 3], 1)[0]:+6.1f} f7Peg {np.polyfit(x7, sm - fig[:, 1], 1)[0]:+6.1f}")
                print(lines[-1], flush=True)
    open(f"{I}/logs/s_ladder_{tag}.log", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
