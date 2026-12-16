"""Audit the Stage 5 fits of each channel: refit the light curves, test the limb-darkening cutoff and measure the noise.

For each channel it reproduces the transit model, refits the depth with the saved and the mu_min = 0.1 limb darkening,
and computes the time-binned residual scatter against its white-noise expectation. Reads `ld_<det>.npy` and
`ld_mu01_<det>.npy`; writes `a4_summary.csv` and prints per-detector statistics.
"""

import numpy as np, glob, pandas as pd, batman, warnings, json
from astropy.io import ascii
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/"
A = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/audit/"


def bm(t, rp, t0, a, inc, u):
    """Return the batman quadratic limb-darkened light curve at times t (period fixed, circular orbit)."""
    p = batman.TransitParams()
    p.t0 = t0
    p.per = 2.8106
    p.rp = rp
    p.a = a
    p.inc = inc
    p.ecc = 0.0
    p.w = 90.0
    p.u = list(u)
    p.limb_dark = "quadratic"
    return batman.TransitModel(p, t).light_curve(p)


def fit(t, y, e, rp0, t0, a, inc, u):
    """Fit the radius ratio and a linear baseline to a light curve; return [rp, offset, slope]."""

    def res(x):
        return (y - bm(t, x[0], t0, a, inc, u) * (x[1] + x[2] * t)) / e

    s = least_squares(res, [rp0, 1.003, 0.0], x_scale=[1e-3, 1e-3, 1e-3])
    return s.x


def beta(r, e):
    """Return the rms of time-binned residuals over its white-noise expectation, for bin sizes 5, 10, 20 and 40."""
    out = {}
    N = len(r)
    s1 = np.std(r)
    for n in (5, 10, 20, 40):
        M = N // n
        b = r[: M * n].reshape(M, n).mean(1)
        exp = s1 / np.sqrt(n) * np.sqrt(M / (M - 1.0))
        out[n] = np.std(b) / exp
    return out


rows = []
for det in ["nrs1", "nrs2"]:
    d = R + det
    ld = np.load(A + f"ld_{det}.npy")
    ld01 = np.load(A + f"ld_mu01_{det}.npy")
    ld01 = np.where(np.isnan(ld01), ld, ld01)
    w = pd.read_csv(glob.glob(d + "/Stage5/*/*/S5_emcee_fitparams_white.csv")[0]).set_index("Parameter")["50th"]
    t0, a, inc = w["t0"], w["a"], w["inc"]
    nch = len(glob.glob(d + "/Stage5/*/*/S5_emcee_fitparams_ch*.csv"))
    for ch in range(nch):
        f = glob.glob(d + f"/Stage5/*/*/*Table_Save_ch{ch:02d}.txt")[0]
        t = ascii.read(f, format="ecsv")
        time = np.array(t["time"])
        y = np.array(t["lcdata"])
        e = np.array(t["lcerr"])
        res = np.array(t["residuals"])
        mod = np.array(t["model"])
        ast = np.array(t["astrophysical model"])
        ok = np.isfinite(y) & np.isfinite(e) & np.isfinite(res) & (e > 0) & (y > 0)
        p = pd.read_csv(glob.glob(d + f"/Stage5/*/*/S5_emcee_fitparams_ch{ch:02d}.csv")[0]).set_index("Parameter")
        pl = pd.read_csv(glob.glob(d + f"/Stage5/*/*/S5_emcee_lsq_fitparams_ch{ch:02d}.csv")[0]).set_index("Parameter")
        rp = p.loc["rp", "50th"]
        rps = 0.5 * (p.loc["rp", "84th"] - p.loc["rp", "16th"])
        rpl = pl.loc["rp", "50th"] if "50th" in pl.columns else pl.loc["rp"].iloc[0]
        # model reproduction check
        m2 = bm(time, rp, t0, a, inc, ld[ch])
        dmod = np.nanmax(np.abs(m2 - ast))
        # refits
        xr = fit(time[ok], y[ok], e[ok], rp, t0, a, inc, ld[ch])
        x01 = fit(time[ok], y[ok], e[ok], rp, t0, a, inc, ld01[ch])
        b = beta(res[ok], e[ok])
        rows.append(
            dict(
                det=det,
                ch=ch,
                wave=t["wavelength"][0],
                n=int(ok.sum()),
                rp=rp,
                rps=rps,
                rp_lsq=rpl,
                ratio=np.std(res[ok]) / np.median(e[ok]),
                dmodel=dmod,
                rp_refit=xr[0],
                rp_mu01=x01[0],
                b5=b[5],
                b10=b[10],
                b20=b[20],
                b40=b[40],
                mean_res_first50=np.mean(res[ok][:50]) * 1e6,
                mean_res_last50=np.mean(res[ok][-50:]) * 1e6,
            )
        )
df = pd.DataFrame(rows)
df.to_csv(A + "a4_summary.csv", index=False)
df["d_refit_ppm"] = (df.rp_refit**2 - df.rp**2) * 1e6
df["d_mu01_ppm"] = (df.rp_mu01**2 - df.rp_refit**2) * 1e6
df["lsq_minus_emcee_sigma"] = (df.rp_lsq - df.rp) / df.rps
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
for det, g in df.groupby("det"):
    print(det)
    print(
        g[
            [
                "ratio",
                "dmodel",
                "d_refit_ppm",
                "d_mu01_ppm",
                "lsq_minus_emcee_sigma",
                "b5",
                "b10",
                "b20",
                "b40",
                "mean_res_first50",
                "mean_res_last50",
            ]
        ]
        .describe()
        .loc[["mean", "std", "min", "50%", "max"]]
        .round(4)
        .to_string()
    )
    print(
        " mean d_mu01 ppm",
        g.d_mu01_ppm.mean(),
        " weighted slope/wavelength corr",
        np.corrcoef(g.wave, g.d_mu01_ppm)[0, 1],
    )
