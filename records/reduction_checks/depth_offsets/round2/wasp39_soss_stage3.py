"""WASP-39b SOSS order 1: which Stage 1-3 makes the -17 ppm between our light curves and Carter et al. 2024's record
light curves (same recipe)? Light curves are built on our bins from the ERS SOSS record's time series of 1D stellar
spectra (Zenodo 7709712, 2_STELLAR_SPECTRA: supreme-SPOON box, supreme-SPOON ATOCA, nirHiss), each fitted with Carter's
orbit and coefficients (as T1/rung 4 of wasp39b/WASP-39b_SOSS_order1.log), linear baseline, 5-sigma running-median clip.
Reports each set minus Carter's record light curves (T1) and minus ours (rung 4), pass-bar weighted.
usage: wasp39_soss_stage3.py
"""
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402
import run_wasp39b as W  # noqa: E402

S = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/"
     "unpacked/zenodo_upload/zenodo_upload/2_STELLAR_SPECTRA/2.1_ALL_STELLAR_SPECTRA")
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2/wasp39"


def clip5(f):
    g = np.where(np.isfinite(f), f, np.nanmedian(f))
    r = g - median_filter(g, size=21, mode="nearest")
    return (np.abs(r) > 5 * 1.4826 * np.median(np.abs(r - np.median(r)))) | ~np.isfinite(f) | (f <= 0)


def binned(t, wl, flux, err, lo, hi):
    f = np.array([np.nansum(flux[:, (wl >= a) & (wl < b)], axis=1) for a, b in zip(lo, hi)])
    e = np.array([np.sqrt(np.nansum(err[:, (wl >= a) & (wl < b)] ** 2, axis=1)) for a, b in zip(lo, hi)])
    n = np.array([np.sum((wl >= a) & (wl < b)) for a, b in zip(lo, hi)])
    return f, e, n


def main():
    v = L.our_visit("WASP-39b_SOSS", "order1")
    with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order1/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rt = h["time"][()].astype(float)
        rf, re_, rm = (h[k][()].astype(float) for k in ("data", "err", "mask"))
        rld, rlo = h["exotic-ld_quad"][()].astype(float), h["wave_low"][()].astype(float)
    idx = [int(np.argmin(np.abs(rlo - a))) for a in v["lo"]]
    co = W.carter_orbit(v["orbit"]["t0"])
    kld = rld[idx]
    eo, ep = v["e_ours"], v["e_pub"]
    d = {}
    d["ours (rung 4)"] = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], co, kld, steps=v["steps"], ramp=v["ramp"], clip=v["clip"])[0]
    d["Carter record (T1)"] = L.fit_all(rt, rf[idx], re_[idx], rm[idx].astype(bool), co, kld)[0]
    print(f"WASP-39b SOSS order 1: {len(idx)} bins {v['lo'].min():.3f}-{v['hi'].max():.3f} um; record times "
          f"{rt[0]:.5f}..{rt[-1]:.5f} n {rt.size}; ours n {v['time'].size}")
    for name in ("supreme-SPOON_box", "supreme-SPOON_atoca", "nirHiss"):
        with h5py.File(f"{S}/{name}_stellar_spectra.h5") as h:
            fl, fe = h["flux_order_1"][()], h["flux_err_order_1"][()]
            if "wavelength_lower_order_1" in h:
                wl = 0.5 * (h["wavelength_lower_order_1"][0] + h["wavelength_upper_order_1"][0])
                t = h["time"][()].astype(float)
            else:
                wl = h["wavelength_order_1"][()]
                t = None
        if t is None:
            t = rt if fl.shape[0] == rt.size else None
            if t is None:
                print(f"  {name}: {fl.shape[0]} integrations, no time axis matching the record ({rt.size}); skipped")
                continue
            tnote = "record times"
        else:
            t = t - 2400000.5 if t[0] > 2.4e6 else t
            tnote = f"own times {t[0]:.5f}..{t[-1]:.5f}"
            if name == "supreme-SPOON_atoca":  # its axis starts 131 s before box's and the record's; refit on box times
                t = tbox
                tnote += "; fitted on the box times"
            if name == "supreme-SPOON_box":
                tbox = t
        f, e, n = binned(t, wl, fl, fe, v["lo"], v["hi"])
        m = np.array([clip5(x) for x in f])
        d[name] = L.fit_all(t, f, e, m, co, kld)[0]
        print(f"  {name}: {fl.shape[0]} integrations ({tnote}); columns per bin {n.min()}-{n.max()}; clipped {m.sum()}")
    print(f"  {'set':22s} minus Carter record (T1)    minus ours (rung 4)")
    for k, x in d.items():
        a, ae = L.delta(x, d["Carter record (T1)"], eo, ep)
        b, be = L.delta(x, d["ours (rung 4)"], eo, ep)
        print(f"  {k:22s} {a:+7.1f} +- {ae:4.1f}            {b:+7.1f} +- {be:4.1f}")
    pd.DataFrame({"wave": v["wave"], **d}).to_csv(f"{OUT}/soss_stage3.csv", index=False)


if __name__ == "__main__":
    main()
