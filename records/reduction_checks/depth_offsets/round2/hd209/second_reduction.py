"""HD 209458b F444W: our light curves against a second, independent Eureka! reduction of the same visit
(Zenodo 22896242, 20 channels of 60 nm), each fitted with one recipe, so any difference is Stages 1-3 (+ binning).

Ours are rebuilt on their 20 bin edges from our Stage 4 pub SpecData (optspec summed over the columns inside the bin,
our wavelength map; masked pixels -> column mean of the integration's good pixels in that bin times n columns).
Both sets: 5-sigma clip against a 21-point running median, same mask for nothing else.
Recipes: A = our orbit, our clip (first 440), our MPS-ATLAS coefficients interpolated to their centres, held;
         B = Xue orbit (a 8.84, i 86.74, t0 59889.72649), trim 990, u1 u2 free.
Also: their published spectrum (EurHarm 'spec') against Xue's table, interpolated, and against ours.
usage: second_reduction.py NPROC
"""
import multiprocessing
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
ZU = f"{P}/records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload"
SPEC = (f"{P}/data/inhouse_reductions/HD209458b_F444W/nrcalong/Stage4_pub/S4_2026-12-18_hd209458b_f444w_nrcalong_run1/"
        "ap5_bg15/S4_hd209458b_f444w_nrcalong_ap5_bg15_SpecData.h5")
OUT = f"{P}/scratch/depth_offsets/round2/hd209"
XUE = dict(t0=59889.72649, per=3.52474859, a=8.84, inc=86.74)


def clip5(f):
    m = median_filter(f, size=21, mode="nearest")
    r = f - m
    s = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    return np.abs(r) > 5 * s


def job(a):
    t, f, e, m, orb, u, clip = a
    d, de, uu, _ = L.fit_channel(t, f, e, m, orb, u, clip=clip)
    return d, de, uu[0], uu[1]


def main():
    nproc = int(sys.argv[1])
    v = L.our_visit("HD209458b_F444W", "nrcalong")
    with h5py.File(f"{ZU}/light curves/HD209_f444w_Eureka_spectroscopic_light_curves.h5") as h:
        tt = h["time"][()].astype(float)
        tf, te = h["data"][()], h["err"][()]
        tm = np.logical_not(h["nan_mask"][()].astype(bool))  # nan_mask True = finite point (27 False)
        lo, hi = h["wave_low"][()], h["wave_hi"][()]
    with h5py.File(SPEC) as h:
        ot = h["time"][()].astype(float)
        sp, se, sm, w = h["optspec"][()].astype(float), h["opterr"][()].astype(float), h["optmask"][()] != 0, h["wave_1d"][()]
    print(f"times: ours {ot[0]:.6f}..{ot[-1]:.6f} n {ot.size}; theirs {tt[0]:.6f}..{tt[-1]:.6f} n {tt.size}; "
          f"max |dt| {np.nanmax(np.abs(ot - tt))*86400:.2f} s")
    sp[sm] = np.nan
    of, oe = [], []
    for a, b in zip(lo, hi):
        c = (w >= a) & (w < b)
        x, ex = sp[:, c], se[:, c]
        n = c.sum()
        of.append(np.nanmean(x, axis=1) * n)
        oe.append(np.sqrt(np.nansum(np.where(np.isfinite(x), ex**2, 0), axis=1)) * n / np.maximum(1, np.isfinite(x).sum(1)))
    of, oe = np.array(of), np.array(oe)
    om = ~np.isfinite(of) | np.array([clip5(f) for f in of])
    tm2 = tm | ~np.isfinite(tf) | np.array([clip5(np.where(np.isfinite(f), f, np.nanmedian(f))) for f in tf])
    print(f"clipped/masked: ours {om.sum()} theirs {tm2.sum()} of {om.size}")
    mid = 0.5 * (lo + hi)
    u = np.column_stack([np.interp(mid, v["wave"], v["ld"][:, k]) for k in (0, 1)])
    res = {}
    with multiprocessing.Pool(nproc) as pool:
        for rec, (orb, uu, clip) in {"A ours": (v["orbit"], u, [(0, 440)]), "B Xue": (XUE, [None] * 20, [(0, 990)])}.items():
            for who, (t, f, e, m) in {"ours": (ot, of, oe, om), "theirs": (tt, tf, te, tm2)}.items():
                r = np.array(pool.map(job, [(t, f[k], e[k], m[k], orb, uu[k], clip) for k in range(20)]))
                res[(rec, who)] = r
    rows = []
    for rec in ("A ours", "B Xue"):
        a, b = res[(rec, "ours")], res[(rec, "theirs")]
        dd = (a[:, 0] - b[:, 0]) * 1e6
        s = np.hypot(a[:, 1], b[:, 1]) * 1e6
        wgt = 1 / s**2
        mm = np.sum(wgt * dd) / np.sum(wgt)
        sc = np.std(dd, ddof=1) / np.sqrt(len(dd))
        print(f"recipe {rec}: ours minus second reduction, weighted mean {mm:+.1f} ppm, error of mean (scatter) {sc:.1f}; "
              f"median {np.median(dd):+.1f}; restricted to 4.0-5.0 um ({np.sum((mid>4.0)&(mid<5.0))} bins) "
              f"{np.mean(dd[(mid>4.0)&(mid<5.0)]):+.1f}")
        for k in range(20):
            rows.append(dict(recipe=rec, wave=mid[k], d_ours=a[k, 0] * 1e6, e_ours=a[k, 1] * 1e6, d_theirs=b[k, 0] * 1e6,
                             e_theirs=b[k, 1] * 1e6, u1_o=a[k, 2], u2_o=a[k, 3], u1_t=b[k, 2], u2_t=b[k, 3]))
    pd.DataFrame(rows).to_csv(f"{OUT}/second_reduction.csv", index=False)
    # published spectra
    s = np.loadtxt(f"{ZU}/transmission spectra/HD209_JWST_NRC_EurHarm_MornEveSpec.txt")
    s = s[s[:, 0] > 3.86][3:] if False else s[(s[:, 1] < 0.031) & (s[:, 0] > 3.85)]
    sw, sd = s[:, 0], s[:, 2] * 1e4
    sel = (v["wave"] > sw.min()) & (v["wave"] < sw.max())
    d_int = np.interp(v["wave"][sel], sw, sd)
    print(f"published second-reduction spectrum (F444W rows, {len(sw)}) interpolated to our {sel.sum()} centres: "
          f"Xue pinned minus it {np.mean((v['d_pub'][sel]*1e6) - d_int):+.1f} ppm (median {np.median(v['d_pub'][sel]*1e6 - d_int):+.1f}); "
          f"ours (production) minus it {np.mean(v['d_emcee'][sel]*1e6 - d_int):+.1f} (median {np.median(v['d_emcee'][sel]*1e6 - d_int):+.1f})")


if __name__ == "__main__":
    main()
