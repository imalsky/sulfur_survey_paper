"""WASP-39b SOSS order 1: each Stage 2-3 variant against the ERS supreme-SPOON box spectra (Zenodo 7709712) and
against our control rerun (V0), on our 108 bins, one fit for all (Carter orbit and coefficients, 5-sigma running
clip; as records/reduction_checks/shared_shift/w39_soss.py). Per set: linear-baseline depth difference (weighted mean,
bin-scatter error) overall and in the four ERS flux quartiles (0 faintest), and kappa (ratio regression on a transit
term, quadratic baseline) white and per quartile (weighted mean of per-bin kappa, independent-bin error).
usage: compare_variants.py SET=path/to/WASP-39_box_spectra_fullres.fits ...   (sets 'prod' and 'V0_control' expected)"""
import sys

import h5py
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift")
import hd209_kappa as K  # noqa: E402
import lib as L  # noqa: E402
import run_wasp39b as W  # noqa: E402
import wasp39_soss_stage3 as S3  # noqa: E402


def ours_box(path):
    with fits.open(path) as x:
        wl = 0.5 * (x[1].data + x[2].data)
        return x[9].data.astype(float), np.nanmedian(wl, axis=0), x[3].data.astype(float), x[4].data.astype(float)


def main():
    paths = dict(a.split("=", 1) for a in sys.argv[1:])
    v = L.our_visit("WASP-39b_SOSS", "order1")
    with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order1/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rld, rlo = h["exotic-ld_quad"][()].astype(float), h["wave_low"][()].astype(float)
    kld = rld[[int(np.argmin(np.abs(rlo - a))) for a in v["lo"]]]
    co = W.carter_orbit(v["orbit"]["t0"])
    lo, hi, n = v["lo"], v["hi"], len(v["lo"])
    with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h:
        fl, fe = h["flux_order_1"][()], h["flux_err_order_1"][()]
        wl = 0.5 * (h["wavelength_lower_order_1"][0] + h["wavelength_upper_order_1"][0])
        tb = h["time"][()].astype(float)
    tb = tb - 2400000.5 if tb[0] > 2.4e6 else tb
    f, e, ncol = S3.binned(tb, wl, fl, fe, lo, hi)
    sets = {"ERS": (f, e)}
    raw = {}
    for name, p in paths.items():
        t, wl2, fl2, fe2 = ours_box(p)
        t = t - 2400000.5 if t[0] > 2.4e6 else t
        assert np.max(np.abs(t - tb)) * 86400 < 1, name
        sets[name] = S3.binned(t, wl2, fl2, fe2, lo, hi)[:2]
        raw[name] = fl2
    t = tb
    masks = {k: np.array([S3.clip5(x) for x in s[0]]) for k, s in sets.items()}
    dep = {k: L.fit_all(t, s[0], s[1], masks[k], co, kld, quad=False)[0] for k, s in sets.items()}
    F = np.array([np.nanmedian(x) for x in sets["ERS"][0]]) / ncol
    qs = np.digitize(F, np.percentile(F, [25, 50, 75]))  # 0 faintest
    wg = 1 / (v["e_ours"] ** 2 + v["e_pub"] ** 2)

    def wmean(dd, s):
        return np.sum(wg[s] * dd[s]) / np.sum(wg[s]), np.std(dd[s], ddof=1) / np.sqrt(s.sum())

    def kap(a, b):
        fa, fb = sets[a][0], sets[b][0]
        db = dep[b]
        k, ek = np.zeros(n), np.zeros(n)
        for i in range(n):
            g = np.logical_not(masks[a][i]) & np.logical_not(masks[b][i])
            k[i], ek[i], _ = K.kappa(t, fa[i] / fb[i], K.transit(t, co, kld[i], db[i]), g)
        allg = np.logical_not(masks[a].any(0)) & np.logical_not(masks[b].any(0))
        dW = np.average(db, weights=wg)
        uW = np.average(kld, axis=0, weights=np.nansum(fb, axis=1))
        kW, ekW, _ = K.kappa(t, np.nansum(fa, 0) / np.nansum(fb, 0), K.transit(t, co, uW, dW), allg)
        return k * 1e6, ek * 1e6, kW * 1e6, ekW * 1e6

    if "prod" in raw and "V0_control" in raw:
        a, b = raw["V0_control"], raw["prod"]
        fr = np.abs(a - b) / np.abs(b)
        print(f"control check, V0 rerun vs production Stage 3 flux: median |frac diff| {np.nanmedian(fr):.2e}, "
              f"99.9th pct {np.nanpercentile(fr, 99.9):.2e}, max {np.nanmax(fr):.2e}")
    print("quartile wavelengths (um): " + "; ".join(
        f"Q{q} {v['wave'][qs == q].min():.2f}-{v['wave'][qs == q].max():.2f}" for q in range(4)))
    pad = " " * 20
    for ref in ("ERS", "V0_control"):
        if ref not in sets:
            continue
        print(f"\n== against {ref}: set - {ref} (ppm); lin = linear-baseline depth difference; kap = ratio regression")
        for name in sets:
            if name == ref:
                continue
            dd = (dep[name] - dep[ref]) * 1e6
            k, ek, kW, ekW = kap(name, ref)
            m, me = wmean(dd, np.ones(n, bool))
            sl = np.polyfit(v["wave"], dd, 1, w=np.sqrt(wg))[0]
            parts = []
            for q in range(4):
                s = qs == q
                lm, le = wmean(dd, s)
                km, ke = np.average(k[s], weights=ek[s] ** -2), np.sum(ek[s] ** -2) ** -0.5
                parts.append(f"Q{q} lin {lm:+6.1f}+-{le:4.1f} kap {km:+6.1f}+-{ke:4.1f}")
            print(f"{name:>18}: lin {m:+6.1f} +- {me:4.1f}  slope {sl:+6.1f} ppm/um  kap white {kW:+6.1f} +- {ekW:4.1f}")
            print(pad + "  ".join(parts))


if __name__ == "__main__":
    main()
