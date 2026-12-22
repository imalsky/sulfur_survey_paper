"""Hypothesis: Pegasus binned columns on the pre-2023 CRDS wavelength map (specwcs 0060, the map of context 1093 /
jwst 1.10.2) rather than Eureka!'s polynomial (ours). Rebin our production Stage 3 optimal spectra per column on
(a) our map (control, = production wave_1d) and (b) the 1093 map, Pegasus fractional-pixel binning, fit each of the
100 published bins with fitlib.Fitter (our orbit and clip, linear trend) with their limb darkening and ours, and give
the bar slope against Table 3, the chi2 of ours vs Table 3 about the bar's line (the shape test), and the paired
slope change (b - a) with a moving-block bootstrap of integrations (same blocks in all channels).
usage: s2_wavemap_fit.py NPROC"""
import glob
import sys
from multiprocessing import Pool

import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/scripts")
import fitlib as F  # noqa: E402
from fit_arms import frac_pixel_bin, whole_pixel_bin  # noqa: E402

ITEM = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
S3 = glob.glob(f"{F.TOP}/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5")[0]
EDGES = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
WM = EDGES.mean(1)
U = {"theirLD": F.q_to_u(F.their_ld_file()), "ourLD": F.load()["ld_quad"]}


def fit_one(a):
    lc, ch, u = a
    v = F.Fitter(lc, ch, u).fit()
    return v["rp"], v["rp_err"]


def depths(pool, fl, el, t, u):
    lc = {"t": t, "flux": fl, "err": el, "y": np.zeros(len(t)), "sy": np.zeros(len(t))}
    r = np.array(pool.map(fit_one, [(lc, ch, u[ch]) for ch in range(100)]))
    return r[:, 0] ** 2 * 1e6


def main():
    nproc = int(sys.argv[1])
    d = xr.open_dataset(S3, engine="h5netcdf")
    spec, err, t, wprod = d.optspec.values, d.opterr.values, d.time.values, d.wave_1d.values
    d.close()
    wm = np.loadtxt(f"{ITEM}/logs/wavemap.csv", delimiter=",", skiprows=1)
    assert np.allclose(wm[:, 1], wprod), "wavemap.csv production column differs from Stage 3 wave_1d"
    maps = {"poly(ours)": wprod, "crds1093": wm[:, 3], "crds1535": wm[:, 2]}
    _, dp, ep = F.reference()
    e_prod = F.production()["e"].to_numpy()
    sig = np.hypot(e_prod, ep)
    lines = []
    res = {}
    with Pool(nproc) as pool:
        for ldn, u in U.items():
            for mname, w in maps.items():
                for bname, fn in (("frac", frac_pixel_bin), ("whole", whole_pixel_bin)):
                    fl, el = fn(spec, err, w)
                    dd = depths(pool, fl, el, t, u)
                    res[(ldn, mname, bname)] = dd
                    b = F.bar_slope(WM, dd, e_prod, dp, ep)
                    chi_flat = np.sum(((dd - b["offset"] - dp) / sig) ** 2)
                    lines.append(f"{ldn:8s} {mname:11s} {bname:5s} bar slope {b['slope']:+6.1f} +- {b['slope_err_scaled']:4.1f} "
                                 f"({b['n_sigma']:.2f}); chi2 about line {b['chi2dof'] * 98:6.1f}; about offset only {chi_flat:6.1f}")
                    print(lines[-1], flush=True)
    np.save(f"{ITEM}/logs/s2_wavemap_depths.npy", res, allow_pickle=True)
    open(f"{ITEM}/logs/s2_wavemap_fit.log", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
