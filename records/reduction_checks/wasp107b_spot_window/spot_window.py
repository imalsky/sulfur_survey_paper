"""Spot-crossing window of the WASP-107b G395H visit (1224/3), from the Sing et al. 2024 white-light record.

The survey's spot-window rule, the same for every visit (records/reduction_checks/wasp80b_spot_window applies it to
WASP-80b). Per detector:
1. batman fit of the published white light curve: transit and the record's linear baseline;
2. smoothed residual: Gaussian filter, sigma 190 s;
3. threshold 1.5 x the std of the smoothed residual out of transit (more than 0.01 d beyond first and fourth contact
   of the fit), in the seed pass and the final pass alike;
4. every run above threshold inside the transit;
5. one refit with those runs (+- 95 s) masked, then the final runs at the same threshold;
6. edges halfway between integrations.
The detectors share the time stamps; the visit's window is where both are above threshold, overlap by overlap.
Orbit free, and fixed to the catalogue orbit of targets.toml (tc from its t0 and period, a/R* 18.164, inc 89.57):
Sing et al.'s own fit (their Extended Data Table 1) is not on disk as text.
Writes results.csv (every detector x orbit x filter width x threshold); prints the log.
"""

import numpy as np, pandas as pd, batman
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d

ROOT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
D = pd.read_csv(ROOT + "records/published_spectra/raw/zenodo_10891400/Sing_2024_Fig1_WASP107b_white_light_curve_data.csv")
OUT = ROOT + "records/reduction_checks/wasp107b_spot_window/results.csv"
P = 5.7214875  # days, targets.toml [WASP-107b_G395H] period (fixed in the fit)
T0, A_RS, INC = 2457584.329899 - 2400000.5, 18.164, 89.57  # targets.toml t0_bjd (as BMJD_TDB), a_rs, inc
SIG_S = [95.0, 190.0, 380.0]  # Gaussian filter sigma in seconds; 190 s is the rule's
SIG_MAIN = 190.0
KS = [1.5, 2.0, 3.0]  # thresholds, x the out-of-transit scatter; 1.5 is the rule's
K_MAIN = 1.5
PAD_S = 95.0  # seconds added each side of a run when masking for the refit
OOT_D = 0.01  # out of transit: more than this (days) beyond first and fourth contact
t = D.iloc[:, 0].values - 2400000.5  # BMJD_TDB
n = len(t)
cad = np.median(np.diff(t)) * 86400
TC = T0 + round((t.mean() - T0) / P) * P  # catalogue-predicted mid-time
PAD = int(round(PAD_S / cad))
print(f"{n} integrations, cadence {cad:.3f} s, span {(t[-1] - t[0]) * 24:.3f} h; catalogue tc {TC:.6f} BMJD_TDB")


def transit(tm, rp, a, inc, q1, q2):
    """Quadratic-limb-darkening batman transit at the record's times."""
    m = batman.TransitParams()
    m.t0, m.per, m.rp, m.a, m.inc, m.ecc, m.w = tm, P, rp, a, inc, 0.0, 90.0
    m.u = [2 * np.sqrt(q1) * q2, np.sqrt(q1) * (1 - 2 * q2)]
    m.limb_dark = "quadratic"
    return batman.TransitModel(m, t).light_curve(m)


def fit(f, e, keep, free_orbit, start=None):
    """Least-squares fit of transit x linear baseline over keep, started from `start` if given.

    Returns (parameter dict, model at every t, parameter vector).
    """

    def model(p):
        tm, a, inc = (p[0], p[1], p[2]) if free_orbit else (TC, A_RS, INC)
        rp, q1, q2, c0, c1 = p[3:] if free_orbit else p
        return transit(tm, rp, a, inc, q1, q2) * (c0 + c1 * (t - TC))

    p0, lo, hi = [0.145, 0.3, 0.3, 1.0, 0.0], [0.1, 0, 0, 0.9, -1], [0.2, 1, 1, 1.1, 1]
    if free_orbit:
        p0, lo, hi = [TC, 18.0, 89.5] + p0, [TC - 0.05, 10, 80] + lo, [TC + 0.05, 30, 90] + hi
    p = least_squares(lambda p: ((f - model(p)) / e)[keep], p0 if start is None else start, bounds=(lo, hi)).x
    tm, a, inc = (p[0], p[1], p[2]) if free_orbit else (TC, A_RS, INC)
    return dict(tm=tm, a=a, inc=inc, rp=p[3] if free_orbit else p[0]), model(p), p


def segments(mask):
    """Every contiguous run of True in mask; list of (i0, i1)."""
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    cut = np.flatnonzero(np.diff(idx) > 1)
    return [(int(a), int(b)) for a, b in zip(np.r_[idx[0], idx[cut + 1]], np.r_[idx[cut], idx[-1]])]


def runs(s, inside, thr):
    """Every contiguous run of s >= thr made only of points in `inside`."""
    return segments(inside & (s >= thr))


def runmask(rr, pad):
    """Boolean mask of the runs rr, each widened by pad integrations."""
    m = np.zeros(n, bool)
    for i0, i1 in rr:
        m[max(i0 - pad, 0) : i1 + pad + 1] = True
    return m


def t14_d(rp, a, inc):
    """Total transit duration (days), circular orbit."""
    b = a * np.cos(np.radians(inc))
    return P / np.pi * np.arcsin(np.sqrt((1 + rp) ** 2 - b**2) / (a * np.sin(np.radians(inc))))


def edges(i0, i1):
    """Window edges halfway between integrations, in BMJD_TDB."""
    lo = 0.5 * (t[i0 - 1] + t[i0]) if i0 > 0 else t[i0]
    hi = 0.5 * (t[i1] + t[i1 + 1]) if i1 < n - 1 else t[i1]
    return lo, hi


def fmt(rr, tm):
    """Runs as 'i0-i1 (+h..+h)' relative to tm."""
    return ", ".join(f"{a}-{b} ({(t[a] - tm) * 24:+.3f}..{(t[b] - tm) * 24:+.3f} h)" for a, b in rr) or "none"


rows = []
final = {}
for det in ["NRS1", "NRS2"]:
    f = D[f"{det}_wlc_flux"].values
    e = D[f"{det}_wlc_flux_err"].values
    for free in (True, False):
        orbit = "free" if free else "fixed"
        rr, pv = [], None
        for it in range(2):  # fit 0: all points (seed); fit 1: the seed runs (+PAD) masked (final)
            keep = ~runmask(rr, PAD)
            par, mod, pv = fit(f, e, keep, free, pv)
            res = f - mod
            T14 = t14_d(par["rp"], par["a"], par["inc"])
            inside = np.abs(t - par["tm"]) < T14 / 2
            oot = np.abs(t - par["tm"]) > T14 / 2 + OOT_D
            s = gaussian_filter1d(res, SIG_MAIN / cad)
            so = np.std(s[oot])
            si = np.std(s[inside & ~runmask(rr, PAD)])  # the old rule's scatter, printed for comparison only
            rr = runs(s, inside, K_MAIN * so)
            print(
                f"{det} {orbit} orbit, fit {it}: tm {par['tm']:.6f} ({(par['tm'] - TC) * 86400:+.0f} s from tc) "
                f"a {par['a']:.2f} inc {par['inc']:.2f} rp {par['rp']:.4f}; rms {np.std(res[keep]) * 1e6:.0f} ppm; "
                f"smoothed scatter out of transit {so * 1e6:.1f} ppm ({oot.sum()} pts; in transit {si * 1e6:.1f}); "
                f"T14 {T14 * 24:.3f} h; runs above {K_MAIN * so * 1e6:.0f} ppm: {fmt(rr, par['tm'])}"
            )
        final[(det, orbit)] = dict(tm=par["tm"], rr=rr, so=so, T14=T14)
        for sig in SIG_S:
            ss = gaussian_filter1d(res, sig / cad)
            sgs = np.std(ss[oot])
            for k in KS:
                for i0, i1 in runs(ss, inside, k * sgs):
                    lo, hi = edges(i0, i1)
                    rows.append(
                        dict(
                            det=det,
                            orbit=orbit,
                            sigma_s=sig,
                            k=k,
                            scatter_oot_ppm=sgs * 1e6,
                            i0=i0,
                            i1=i1,
                            n_int=i1 - i0 + 1,
                            start_bmjd=lo,
                            end_bmjd=hi,
                            start_h=(lo - par["tm"]) * 24,
                            end_h=(hi - par["tm"]) * 24,
                            length_min=(hi - lo) * 1440,
                            peak_ppm=ss[i0 : i1 + 1].max() * 1e6,
                            mean_raw_ppm=res[i0 : i1 + 1].mean() * 1e6,
                            tm=par["tm"],
                            t14_h=T14 * 24,
                        )
                    )

df = pd.DataFrame(rows)
df.to_csv(OUT, index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
pd.set_option("display.max_rows", 500)
print("\nRuns of each detector (orbit x filter width x threshold; h relative to its fitted tm):")
cols = ["det", "orbit", "sigma_s", "k", "scatter_oot_ppm", "i0", "i1", "n_int", "start_h", "end_h", "length_min"]
print(df[cols + ["peak_ppm", "mean_raw_ppm"]].round(3).to_string())

# The visit's window: where both detectors are above threshold, run by run (190 s, 1.5x)
print(f"\n== Windows at {SIG_MAIN:.0f} s, {K_MAIN}x: overlap of NRS1 and NRS2 (edges halfway between integrations) ==")
win = {}
for orbit in ("free", "fixed"):
    a, b = final[("NRS1", orbit)], final[("NRS2", orbit)]
    tm = 0.5 * (a["tm"] + b["tm"])
    win[orbit] = segments(runmask(a["rr"], 0) & runmask(b["rr"], 0))
    print(f"{orbit} orbit (mean tm {tm:.6f} BMJD_TDB): NRS1 {fmt(a['rr'], tm)}; NRS2 {fmt(b['rr'], tm)}")
    for i0, i1 in win[orbit]:
        lo, hi = edges(i0, i1)
        print(
            f"  window: integrations {i0}-{i1} ({i1 - i0 + 1}), BMJD_TDB {lo:.6f}-{hi:.6f}, "
            f"{(lo - tm) * 24:+.3f} to {(hi - tm) * 24:+.3f} h after tm, {(hi - lo) * 1440:.1f} min"
        )
    if not win[orbit]:
        print("  window: none")
same = len(win["free"]) == len(win["fixed"]) and all(
    abs(p[0] - q[0]) <= 1 and abs(p[1] - q[1]) <= 1 for p, q in zip(win["free"], win["fixed"])
)
print(
    "Free and fixed orbit: "
    + ("every edge within one integration" if same else "differ by more than one integration (or a run)")
)
