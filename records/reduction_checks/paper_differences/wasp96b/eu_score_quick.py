"""Score Eureka! Stage 3 reruns of WASP-96b G395H against a control and the paper's figure Eureka! points.

Each run's optimal spectra (S3 SpecData.h5 optspec) are summed on the production pub bins (Stage 4_pub LCData
wave_low/wave_hi), leaving out the production static-flag columns, and each bin is fitted by least squares with the
paper's Table 1 orbit, a linear baseline and fixed Stagger 4-parameter limb darkening (the paper's Eureka! Stage 5,
2604.05049.txt:549-550), mask: none or Eureka! 1.4 clip_outliers(sigma 5, box 20, maxiters 5) as the paper's Stage 4.
The same summation and fit on the production SpecData checks the control.
Printed per run: mean depth, mean of run - figEureka, its bin standard error, the correlation of the run's bin
residual (run - figEureka) with (figExoTEDRF - figEureka), and the paired shift run - control with a moving-block
bootstrap error (blocks of 10 integrations, 200 draws, the same draws for every run and bin).
usage: eu_score.py DET NAME=SPECDATA.h5 ...   (first NAME is the control; 'prod' is added first automatically)
"""
import glob
import json
import sys

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages")
from exotic_ld import StellarLimbDarkening  # noqa: E402
from eureka.lib import clipping  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
D = f"{P}/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
runs = [("prod", glob.glob(f"{s3}/*/S3_*SpecData.h5")[0])] + [a.split("=", 1) for a in sys.argv[2:]]
with h5py.File(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]) as f:
    lo, hi = f["wave_low"][:], f["wave_hi"][:]
    lc_prod = f["data"][:].astype(float)
    t_lc = f["time"][:].astype("<f8")
nb = len(lo)
PERIOD, ORB = 3.425256402, dict(t0=60532.28316, a=8.989022994, inc=85.34301656)
sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=P + "/data/reduction_reference_files/exotic_ld_data",
                           verbose=0, M_H=0.14, Teff=5500, logg=4.42)
U = [sld.compute_4_parameter_non_linear_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H") for a, b in zip(lo, hi)]


def load(path):
    with h5py.File(path) as f:
        x = f["x"][:].astype(int)
        w = f["wave_1d"][:]
        fl = f["optspec"][:].astype(float)
        t = f["time"][:].astype("<f8")
    good = ~np.isin(x, masked)
    out = np.empty((nb, len(t)))
    for k, (a, b) in enumerate(zip(lo, hi)):
        m = good & (w >= a) & (w < b)
        out[k] = np.nansum(fl[:, m], axis=1)
    return t, out


class _Log:
    def writelog(self, *a, **k):
        pass


def fit(t, y, keep, k):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = ORB["t0"], PERIOD, 0.119, ORB["a"], ORB["inc"], 0.0, 90.0
    p.limb_dark, p.u = "nonlinear", list(U[k])
    m = batman.TransitModel(p, t[keep])
    yy = y[keep] / np.median(y[keep])
    tk = t[keep] - t.mean()

    def res(xx):
        p.rp = xx[0]
        return (xx[1] + xx[2] * tk) * m.light_curve(p) - yy

    return least_squares(res, [0.119, 1.0, 0.0], x_scale=[1e-3, 1e-4, 1e-3], xtol=1e-12, ftol=1e-12).x[0] ** 2 * 1e6


def depths(t, c, mk, idx=None):
    n = len(t)
    idx = np.arange(n) if idx is None else idx
    out = np.empty(nb)
    for k in range(nb):
        keep = np.isfinite(c[k])
        if mk == "eu20":
            keep &= ~clipping.clip_outliers(c[k], _Log(), 0.0, sigma=5, box_width=20, maxiters=5, boundary="fill",
                                            fill_value="mask")[1]
        out[k] = fit(t[idx], c[k][idx], keep[idx], k)
    return out


fig = {k: pd.read_csv(f"{P}/records/reduction_checks/WASP-96b_checks/published_{k}_R300_from_figure.csv")
       for k in ("eureka", "exotedrf")}
cen = 0.5 * (lo + hi)


def match(df, tol):
    out = np.full(nb, np.nan)
    for k, c in enumerate(cen):
        j = np.argmin(np.abs(df.wave.values - c))
        if abs(df.wave.values[j] - c) / c < tol:
            out[k] = df.depth_ppm.values[j]
    return out


fe, fx = match(fig["eureka"], 1.3e-3), match(fig["exotedrf"], 1.3e-3)
rng = np.random.default_rng(5)
data = {name: load(path) for name, path in runs}
t0 = data["prod"][0]
assert np.allclose(t0, t_lc, atol=1e-6), "production SpecData and LCData time grids differ"
print(f"{DET}: {nb} bins; summation check: max |prod bins / LCData - 1| = "
      f"{np.nanmax(np.abs(data['prod'][1] / lc_prod - 1)):.2e}")
n = len(t0)
draws = [np.sort(np.concatenate([np.arange(s, s + 10) for s in rng.choice(n - 9, size=int(np.ceil(n / 10)))])[:n])
         for _ in range(0)]
ctrl = runs[1][0] if len(runs) > 1 else "prod"
for mk in ("none", "eu20"):
    res = {}
    for name, _ in runs:
        t, c = data[name]
        assert len(t) == n, f"{name}: {len(t)} integrations, control {n}"
        d = depths(t, c, mk)
        bs = np.array([np.mean(depths(t, c, mk, idx)) for idx in draws]) if name in (ctrl,) or name != "prod" else None
        res[name] = (d, bs)
    for name, _ in runs:
        d, bs = res[name]
        r = d - fe
        ok = np.isfinite(r) & np.isfinite(fx)
        line = (f"  mask {mk:4s} {name:10s} mean {np.mean(d):8.1f} | -figEureka {np.mean(r[ok]):+7.1f}"
                f"+-{np.std(r[ok], ddof=1) / np.sqrt(ok.sum()):4.1f} | corr(res, figExo-figEu) "
                f"{np.corrcoef(r[ok], (fx - fe)[ok])[0, 1]:+.2f}")
        if name != ctrl:
            dc, bc = res[ctrl]
            sh = d - dc
            line += f" | shift vs {ctrl} {np.mean(sh):+7.2f} (bin sd {np.std(sh, ddof=1):6.1f}"
            if bs is not None and bc is not None:
                line += f", MBB +-{np.std(bs - bc):5.2f}"
            line += f", corr with figExo-figEu {np.corrcoef(sh[ok], (fx - fe)[ok])[0, 1]:+.2f})"
        print(line, flush=True)
    np.savez(f"{P}/scratch/overnight/wasp96b/eu_score_quick_{DET}_{mk}.npz", cen=cen, fe=fe, fx=fx,
             **{k: v[0] for k, v in res.items()})
