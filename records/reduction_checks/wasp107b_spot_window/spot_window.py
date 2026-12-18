"""Spot-crossing window of the WASP-107b G395H visit (1224/3), from the Sing et al. 2024 white-light record.
Per detector: batman fit (free t0, rp/rs, a/rs, inc, q1, q2, linear baseline) -> mask the spotted stretch -> refit once
-> Gaussian-smooth the residual -> window = contiguous stretch after mid-transit above K x scatter. Writes results.csv.
"""

import numpy as np, pandas as pd, batman, sys
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d

ROOT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
D = pd.read_csv(ROOT + "data/published_spectra/raw/zenodo_10891400/Sing_2024_Fig1_WASP107b_white_light_curve_data.csv")
OUT = ROOT + "records/reduction_checks/wasp107b_spot_window/results.csv"
P = 5.7214875  # days, targets.toml [WASP-107b_G395H] period (fixed in the fit)
T14 = 2.73864 / 24  # days, targets.toml t14_h
SIG = 10  # Gaussian filter sigma, integrations (190 s)
PAD = 5  # integrations added each side of a window when masking for the refit
t = D.iloc[:, 0].values
cad = np.median(np.diff(t))
TC0 = 2457584.329899 + round((t.mean() - 2457584.329899) / P) * P  # catalogue-predicted mid-time
print(f"{len(t)} integrations, cadence {cad * 86400:.3f} s, span {(t[-1] - t[0]) * 24:.3f} h; predicted tc {TC0:.5f}")


def model(p, tt):
    """Transit model times a linear baseline, at times tt (BJD_TDB) for parameters p."""
    tm, rp, a, inc, q1, q2, c0, c1 = p
    m = batman.TransitParams()
    m.t0 = tm
    m.per = P
    m.rp = rp
    m.a = a
    m.inc = inc
    m.ecc = 0.0
    m.w = 90.0
    m.u = [2 * np.sqrt(q1) * q2, np.sqrt(q1) * (1 - 2 * q2)]
    m.limb_dark = "quadratic"
    return batman.TransitModel(m, tt).light_curve(m) * (c0 + c1 * (tt - TC0))


def fit(f, e, keep):
    """Least-squares fit of model to flux f with errors e over the points in keep."""
    lo = [TC0 - 0.05, 0.1, 10, 80, 0, 0, 0.9, -1]
    hi = [TC0 + 0.05, 0.2, 30, 90, 1, 1, 1.1, 1]
    r = least_squares(
        lambda p: (f[keep] - model(p, t[keep])) / e[keep], [TC0, 0.145, 18, 89.5, 0.3, 0.3, 1, 0], bounds=(lo, hi)
    )
    return r.x


def stretch(s, x, thr, seed_lo=0.0, seed_hi=1.4):
    """Contiguous run of s above thr around its maximum for x (h after mid-transit) in [seed_lo, seed_hi].

    Returns (i0, i1), or None.
    """
    idx = np.flatnonzero((x > seed_lo) & (x < seed_hi))
    ip = idx[np.argmax(s[idx])]
    if s[ip] < thr:
        return None
    i0 = ip
    i1 = ip
    while i0 > 0 and s[i0 - 1] >= thr:
        i0 -= 1
    while i1 < len(s) - 1 and s[i1 + 1] >= thr:
        i1 += 1
    return i0, i1


def scatter(s, x, win, tm):
    """Std of the smoothed residual over the in-transit points outside the window (+PAD)."""
    ok = np.abs(t - tm) < T14 / 2
    if win is not None:
        ok &= ~((np.arange(len(t)) >= win[0] - PAD) & (np.arange(len(t)) <= win[1] + PAD))
    return np.std(s[ok]), ok.sum()


rows = []
log = {}
for det in ["NRS1", "NRS2"]:
    f = D[f"{det}_wlc_flux"].values
    e = D[f"{det}_wlc_flux_err"].values
    keep = np.ones(len(t), bool)
    win = None
    for it in range(
        2
    ):  # fit 0: all points; fit 1: refit with the fit-0 window (+PAD) masked and left out of the scatter
        p = fit(f, e, keep)
        res = f - model(p, t)
        s = gaussian_filter1d(res, SIG)
        x = (t - p[0]) * 24
        sg, n = scatter(s, x, win, p[0])
        w = stretch(s, x, 2 * sg)
        print(
            f"{det} fit {it}: tm {p[0]:.6f} rp {p[1]:.4f} a {p[2]:.2f} inc {p[3]:.2f} q1 {p[4]:.3f} q2 {p[5]:.3f}; "
            f"rms {np.std(res[keep]) * 1e6:.0f} ppm; smoothed scatter {sg * 1e6:.1f} ppm ({n} pts); window(2x) {w}"
        )
        if it < 1:
            win = w
            keep = np.ones(len(t), bool)
            if win is not None:
                keep[win[0] - PAD : win[1] + PAD + 1] = False
    log[det] = dict(p=p, res=res, s=s, x=x, sg=sg, win=w, keep=keep, e=e)
    # thresholds and filter widths on the final fit
    for sig in [5, 10, 20]:
        ss = gaussian_filter1d(res, sig)
        sgs, _ = scatter(ss, x, win, p[0])
        for k in [1.5, 2, 3]:
            w = stretch(ss, x, k * sgs)
            if w is None:
                rows.append(dict(det=det, sigma_int=sig, k=k))
                continue
            i0, i1 = w
            rows.append(
                dict(
                    det=det,
                    sigma_int=sig,
                    k=k,
                    scatter_ppm=sgs * 1e6,
                    i0=i0,
                    i1=i1,
                    n_int=i1 - i0 + 1,
                    start_bjd=t[i0],
                    end_bjd=t[i1],
                    start_bmjd=t[i0] - 2400000.5,
                    end_bmjd=t[i1] - 2400000.5,
                    length_min=(t[i1] - t[i0]) * 1440,
                    start_h_after_tm=x[i0],
                    end_h_after_tm=x[i1],
                    peak_ppm=ss[i0 : i1 + 1].max() * 1e6,
                    tm_bjd=p[0],
                    rp=p[1],
                    a=p[2],
                    inc=p[3],
                )
            )

df = pd.DataFrame(rows)
df.to_csv(OUT, index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(
    df[
        [
            "det",
            "sigma_int",
            "k",
            "scatter_ppm",
            "i0",
            "i1",
            "n_int",
            "start_h_after_tm",
            "end_h_after_tm",
            "length_min",
            "peak_ppm",
        ]
    ]
    .round(3)
    .to_string()
)

# combined window (both detectors above threshold: overlap), sigma 10
print("\nCombined (overlap of NRS1 and NRS2), filter sigma 10 integrations:")
for k in [1.5, 2, 3]:
    a = df[(df.det == "NRS1") & (df.sigma_int == SIG) & (df.k == k)].iloc[0]
    b = df[(df.det == "NRS2") & (df.sigma_int == SIG) & (df.k == k)].iloc[0]
    if np.isnan(a.get("i0", np.nan)) or np.isnan(b.get("i0", np.nan)):
        print(f"k={k}: no stretch in one detector")
        continue
    i0 = int(max(a.i0, b.i0))
    i1 = int(min(a.i1, b.i1))
    if i1 < i0:
        print(f"k={k}: no overlap")
        continue
    tm = 0.5 * (a.tm_bjd + b.tm_bjd)
    u0, u1 = int(min(a.i0, b.i0)), int(max(a.i1, b.i1))
    print(
        f"k={k}: integrations {i0}-{i1} ({i1 - i0 + 1}); BJD_TDB {t[i0]:.6f} - {t[i1]:.6f}; "
        f"BMJD_TDB {t[i0] - 2400000.5:.6f} - {t[i1] - 2400000.5:.6f}; "
        f"{(t[i1] - t[i0]) * 1440:.1f} min; {(t[i0] - tm) * 24:.3f} to {(t[i1] - tm) * 24:.3f} h "
        f"after mean fitted tm {tm:.6f}"
    )
    print(
        f"      union: integrations {u0}-{u1}; BMJD_TDB {t[u0] - 2400000.5:.6f} - {t[u1] - 2400000.5:.6f}; "
        f"{(t[u1] - t[u0]) * 1440:.1f} min"
    )
print("\nFitted mid-times: NRS1 %.6f, NRS2 %.6f BJD_TDB" % (log["NRS1"]["p"][0], log["NRS2"]["p"][0]))
for det in log:
    L = log[det]
    w = L["win"]
    if w is not None:
        print(
            det,
            "fit-1 2x window integrations",
            w,
            "peak smoothed residual %.0f ppm" % (L["s"][w[0] : w[1] + 1].max() * 1e6),
            "raw mean residual in window %.0f ppm" % (L["res"][w[0] : w[1] + 1].mean() * 1e6),
        )
