"""HD 189733b F444W, the Fu check redone (review point A):
1. Fu's chromatic correction with the 2.7 % dimming Fu et al. 2024 state for the F444W visit (fu24_hd189.txt:208-212),
   against the 1 % used before (f444w_slope/s5_fu.py), so the emulated (uncorrected) Fu arm is compared with the
   tabled Fu with the correction removed.
2. Fu's amplifier-specific common-mode correction (fu24_hd189.txt:1080-1092): fit the white light of each amplifier,
   and use its residual as a regressor scaled per channel in that amplifier. Applied to the 6-row Fu-background arm
   (s6_fu of process_opt.py).
All arms fitted with fitlib322.Fitter (production model) and the F444W orbit, identical masks.
Writes outopt444/fu_cm444.csv; log to stdout.
"""
import glob
import sys

import h5py
import numpy as np
import pandas as pd
import xarray as xr

HC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks"
sys.path.insert(0, f"{HC}/f322w2_slope")
from fitlib322 import Fitter  # noqa: E402

sys.path.pop(0)
sys.path.insert(0, f"{HC}/f444w_slope")
import fitlib as F4  # noqa: E402

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
OUT = f"{O}/outopt444"
BOX1 = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg/seg001.npz"
X0 = 738  # production xwindow start (S3 ecf), detector column of production column 0
AMP_EDGES = (512, 1024, 1536)


def slope(w, d, sig):
    return np.polyfit(w - w.mean(), d, 1, w=1 / sig)[0]


def B(lam_um, T):
    h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23
    lam = lam_um * 1e-6
    return 1 / lam**5 / np.expm1(h * c / (lam * k * T))


def fu_correction(lo, hi, dim):
    """Chromatic part of Fu's nightside plus unocculted-spot corrections, as s5_fu.py, with dimming `dim`."""
    lam = np.linspace(3.9, 4.95, 200)
    D = 0.0244
    night = D * (D * B(lam, 1011) / B(lam, 5052)) * 1e6
    f = dim / (1 - B(0.6, 4250) / B(0.6, 5052))
    spot = -D * f * (1 - B(lam, 4250) / B(lam, 5052)) * 1e6
    c = night + spot
    return np.array([c[(lam >= a) & (lam < b)].mean() for a, b in zip(lo, hi)])


def depth(t, f, u, common=None):
    e = np.full(len(f), np.std(np.diff(f)) / np.sqrt(2))
    v = Fitter(t, f, e, u, orbit=F4.ORBIT, common=common).fit()
    return v["rp"] ** 2 * 1e6, v


def main():
    z = [np.load(f) for f in sorted(glob.glob(f"{OUT}/opt_seg*.npz"))]
    assert len(z) == 11
    t = np.concatenate([s["time"] for s in z]) - F4.TIME_OFFSET
    s6 = np.concatenate([s["s6_fu"] for s in z], axis=0)
    with h5py.File(glob.glob(f"{F4.TOP}/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
        optspec = h["optspec"][:]
    eu_box = np.load(BOX1)["eu"]
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.nanmedian(optspec[: len(eu_box)] / eu_box, axis=0)
    fin = np.isfinite(g)
    g = np.interp(np.arange(len(g)), np.flatnonzero(fin), g[fin])
    s6 = s6 * g[None, :]
    d = xr.open_dataset(F4.lcfile("pub"))
    lc, msk = d.data.values.copy(), d.mask.values
    wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
    d.close()
    base = pd.read_csv(f"{HC}/f444w_slope/logs/s1_baseline.csv")
    fu = pd.read_csv(f"{HC}/f444w_slope/logs/s5_fu.csv")
    sig = base.sigma_bar.values
    wmid = 0.5 * (wlo + whi)
    keep = np.ones(len(t), bool)
    keep[: F4.CLIP] = False
    amp_of_col = np.searchsorted(np.array(AMP_EDGES), X0 + np.arange(len(wave)), side="right")
    okall = keep.copy()
    for ib in range(len(wlo)):
        okall &= ~msk[ib] & np.isfinite(lc[ib])
    # white light of each amplifier (columns inside the bins), its residual against the production model
    incols = np.zeros(len(wave), bool)
    for a, b in zip(wlo, whi):
        incols |= (wave >= a) & (wave < b)
    resid = {}
    for amp in np.unique(amp_of_col[incols]):
        cols = incols & (amp_of_col == amp)
        wl = np.nansum(s6[:, cols], axis=1)
        ok = okall & np.isfinite(wl)
        u_mid = ldq[np.argmin(np.abs(wmid - np.median(wave[cols])))]
        _, v = depth(t[ok], wl[ok], u_mid)
        Fw = Fitter(t[ok], wl[ok], np.ones(ok.sum()), u_mid, orbit=F4.ORBIT)
        r = np.full(len(t), np.nan)
        r[ok] = Fw.f / Fw.model(v) - 1
        resid[amp] = r
        print(f"amplifier {amp}: {cols.sum()} columns, {wave[cols].min():.3f}-{wave[cols].max():.3f} um, "
              f"white residual rms {np.nanstd(r) * 1e6:.0f} ppm", flush=True)
    rows = []
    for ib in range(len(wlo)):
        cols = (wave >= wlo[ib]) & (wave < whi[ib])
        amp = np.bincount(amp_of_col[cols]).argmax()
        f6 = np.nansum(s6[:, cols], axis=1)
        ok = okall & np.isfinite(f6) & np.isfinite(resid[amp])
        dp, _ = depth(t[ok], lc[ib][ok], ldq[ib])
        d6, _ = depth(t[ok], f6[ok], ldq[ib])
        d6c, v = depth(t[ok], f6[ok], ldq[ib], common=resid[amp][ok])
        rows.append({"wave": wmid[ib], "amp": amp, "prod": dp, "s6_fu": d6, "s6_fu_cm": d6c, "kc": v["kc"]})
        print(ib, round(wmid[ib], 3), amp, round(dp, 1), round(d6, 1), round(d6c, 1), flush=True)
    tab = pd.DataFrame(rows)
    tab.to_csv(f"{OUT}/fu_cm444.csv", index=False)
    ours_fu = base.d_emcee.values - fu.d_fu_rebinned.values
    zh_fu = fu.d_zhang.values - fu.d_fu_rebinned.values
    print("\nslopes (ppm/um, fixed weights 1/sigma_bar)")
    print(f"common-mode effect s6_fu_cm - s6_fu: {slope(wmid, tab.s6_fu_cm - tab.s6_fu, sig):+.1f}")
    print(f"predicted ours - Fu(uncorrected), no cm: {slope(wmid, tab['prod'] - tab.s6_fu, sig):+.1f}")
    print(f"predicted ours - Fu(uncorrected), cm:    {slope(wmid, tab['prod'] - tab.s6_fu_cm, sig):+.1f}")
    for dim in (0.01, 0.027):
        c = fu_correction(wlo, whi, dim)
        print(f"dimming {dim:.3f}: correction slope {slope(wmid, c, sig):+.1f}, mean {c.mean():+.1f}; "
              f"tabled ours - Fu(uncorr) {slope(wmid, ours_fu + c, sig):+.1f}; "
              f"tabled Zhang - Fu(uncorr) {slope(wmid, zh_fu + c, sig):+.1f}")
    print(f"tabled ours - Fu (corrected) {slope(wmid, ours_fu, sig):+.1f}; Zhang - Fu (corrected) "
          f"{slope(wmid, zh_fu, sig):+.1f}")
    zp = pd.read_csv(f"{OUT}/fitopt_bins.csv")
    for k in ("zh", "sparta"):
        dz = zp[f"depth_{k}"].values
        print(f"predicted Zhang({k}) - Fu(uncorrected): no cm {slope(wmid, dz - tab.s6_fu, sig):+.1f}, "
              f"cm {slope(wmid, dz - tab.s6_fu_cm, sig):+.1f}")


if __name__ == "__main__":
    main()
