"""Spot-crossing windows of WASP-80b F444W (1185/103) and MIRI LRS (1177/1).

From the Triantafillides et al. 2026 records.

usage: spot_window.py RECORD_24953069 RECORD_25105532_FINAL_EUREKARESULTS OUT_DIR
Writes OUT_DIR/results.csv (residual windows, every light curve x filter width x threshold x orbit) and
OUT_DIR/footprint.csv (fleck footprint of each fixed spot); prints the log.

Two derivations, each from the published record only:
A. Residual window, the survey's rule (the same for every visit; records/reduction_checks/wasp107b_spot_window applies
   it to WASP-107b): batman fit of the published white light curve (transit and the record's own baseline);
   Gaussian-smoothed residual, sigma 190 s; threshold 1.5 x the std of the smoothed residual out of transit (more than
   0.01 d beyond first and fourth contact of the fit), in the seed pass and the final pass alike; every in-transit run
   above it; one refit with those runs (+- 95 s) masked, then the final runs at the same threshold; edges halfway
   between integrations. Orbit free, and fixed to the record's joint-fit ephemeris (Triantafillides et al. Sec. 3.6,
   with the spots masked). F444W takes its window from the simultaneous F210M photometry, as the paper does
   (Sec. 3.5); the grism curve is a cross-check only. MIRI uses its own white light curve.
B. Fleck footprint (a cross-check): the record's fixed spots (the maximum-probability values of their broadband fits,
   held fixed in their spectral fits), evaluated as Eureka! 1.4 does (fleck fast mode, rotation period 3650000 d,
   time_ref 0, stellar inclination 90 deg, real BMJD_TDB time stamps): the window is where the spotted model differs
   from the spotless one.
"""

import sys

import astropy.units as u
import batman
import fleck
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

REC, ECF, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
# Record ephemeris (25105532 *_fitpar.epf and the paper's tshirt section, Triantafillides et al. Sec. 3.7.3)
PER, T0, INC, A_RS = 3.06785192079346, 56486.92500202, 88.985, 12.65
SIG_S = [95.0, 190.0, 380.0]  # Gaussian filter sigma in seconds; 190 s is the WASP-107b width (10 x 18.96 s)
SIG_MAIN = 190.0
KS = [1.5, 2.0, 3.0]  # thresholds, x the out-of-transit scatter; 1.5 is the rule's
K_MAIN = 1.5
PAD_S = 95.0  # seconds added each side of a run when masking for the refit (WASP-107b: 5 x 18.96 s)
OOT_D = 0.01  # out of transit: more than this (days) beyond first and fourth contact
SPOT_ROT_D = 3650000.0  # Eureka! 1.4 AstroModel default when spotrot is not given (fleck fast mode)
FINE_S = 1.0  # time step of the footprint grid, seconds

# Fixed spots of the record's spectral fits (25105532 epf files), (rad, lat, lon), and the contrast used here
SPOTS = {
    "F444W": dict(
        epf="F444W_ECFs/S5_WASP80b_transit_F444W_Arnold_withSpots_fitpar.epf",
        spots=[
            (0.10269084159152918, -12.85916693825341, 18.9151709012125),
            (0.19647802176170395, -18.112023318069422, 38.60370705178224),
            (0.14540907713407195, -18.616240740172525, 61.767293353348315),
        ],
        rp=0.1708,
        con=0.9803233412690399,
        con_src="the epf's starting value (the paper's fitted broadband value is 0.9798, Sec. 3.7.2)",
        u_white=[0.14, 0.23],  # F444W_ECFs/broadband/S5_WASP80b_transit_LW+SW_F444W_fitpar_LUpriors.epf, quadratic
    ),
    "MIRI": dict(
        epf="LRS_ECFs/S5_wasp80b_transit_white_fitpar.epf",
        spots=[
            (0.03215964987242742, -21.23788017253613, -25.38264569388808),
            (0.05661312242437391, -3.6279208297437657, 21.831783975178197),
            (0.04694262811415624, -13.470782054260514, 43.488320462179345),
        ],
        rp=0.17114,
        con=0.970,
        con_src="the paper's fitted value (Sec. 3.8.1), not the epf's starting value 0.76576",
        u_white=[0.042, 0.149],  # the same epf, quadratic
    ),
}


def load():
    """The three published white light curves: (name, visit, time BMJD_TDB, flux, err, kept-index slice, baseline)."""
    out = []
    h = fits.open(REC + "/broadband_light_curve_F444W.fits")
    t = h["TIME"].data.astype(float)
    f = h[0].data[:, 0].astype(float)
    e = h["SIGMA"].data[:, 0].astype(float)
    out.append(
        ("F444W_grism", "F444W", t, f, e, slice(75, len(t) - 75), "linear")
    )  # S5 manual_clip [[None,75],[-75,None]]
    h = fits.open(REC + "/shortwave_F444W.fits")
    t = h["TIME"].data.astype(float) - 2400000.5  # BJD_TDB (matches the ORIG HEADER BJDMID to 1e-5 s)
    f = h[0].data[:, 0].astype(float)
    e = h["PHOT ERR"].data[:, 0].astype(float)
    out.append(("F210M_phot", "F444W", t, f / np.median(f), e / np.median(f), slice(150, len(t) - 75), "quadratic"))
    h = h5py.File(REC + "/broadband_light_curve_MIRI.h5", "r")
    t = h["time"][:].astype(float)  # attribute time_units BMJD_TDB
    f = h["data"][0].astype(float)
    e = h["err"][0].astype(float)
    out.append(
        ("MIRI_white", "MIRI", t, f / np.median(f), e / np.median(f), slice(800, len(t)), "linear+ramp")
    )  # broadband manual_clip [[None,800]]
    return out


def transit(tt, tm, rp, a, inc, q1, q2):
    """Quadratic-limb-darkening batman transit at times tt."""
    m = batman.TransitParams()
    m.t0, m.per, m.rp, m.a, m.inc, m.ecc, m.w = tm, PER, rp, a, inc, 0.0, 90.0
    m.u = [2 * np.sqrt(q1) * q2, np.sqrt(q1) * (1 - 2 * q2)]
    m.limb_dark = "quadratic"
    return batman.TransitModel(m, tt).light_curve(m)


def fit(t, f, e, keep, tc, base, free_orbit, start=None):
    """Least-squares fit, started from `start` if given.

    Returns (parameter dict, model at every t, parameter vector).
    """
    nb = {"linear": 2, "quadratic": 3, "linear+ramp": 4}[base]
    t_loc = t - t[keep][0]

    def model(p):
        tm, a, inc = (p[0], p[1], p[2]) if free_orbit else (tc, A_RS, INC)
        q = p[3:] if free_orbit else p
        tr = transit(t, tm, q[0], a, inc, q[1], q[2])
        b = q[3 : 3 + nb]
        dt = t - tc
        if base == "linear":
            bl = b[0] + b[1] * dt
        elif base == "quadratic":
            bl = b[0] + b[1] * dt + b[2] * dt**2
        else:
            bl = (b[0] + b[1] * dt) * (1 + b[2] * np.exp(-b[3] * t_loc))
        return tr * bl

    p0 = [0.171, 0.3, 0.3, 1.0, 0.0] + {"linear": [], "quadratic": [0.0], "linear+ramp": [0.0, 50.0]}[base]
    lo = [0.12, 0, 0, 0.9, -1] + {"linear": [], "quadratic": [-10], "linear+ramp": [-0.1, 1.0]}[base]
    hi = [0.22, 1, 1, 1.1, 1] + {"linear": [], "quadratic": [10], "linear+ramp": [0.1, 2000.0]}[base]
    if free_orbit:
        p0 = [tc, A_RS, INC] + p0
        lo = [tc - 0.02, 8, 84] + lo
        hi = [tc + 0.02, 18, 90] + hi
    r = least_squares(lambda p: ((f - model(p)) / e)[keep], p0 if start is None else start, bounds=(lo, hi))
    p = r.x
    tm, a, inc = (p[0], p[1], p[2]) if free_orbit else (tc, A_RS, INC)
    return dict(tm=tm, a=a, inc=inc, rp=(p[3] if free_orbit else p[0])), model(p), p


def runs(s, inside, thr):
    """Every contiguous run of s >= thr made only of points in `inside`; list of (i0, i1)."""
    ok = inside & (s >= thr)
    idx = np.flatnonzero(ok)
    if idx.size == 0:
        return []
    cut = np.flatnonzero(np.diff(idx) > 1)
    return [(int(a), int(b)) for a, b in zip(np.r_[idx[0], idx[cut + 1]], np.r_[idx[cut], idx[-1]])]


def runmask(n, rr, pad):
    """Boolean mask of the runs rr, each widened by pad integrations."""
    m = np.zeros(n, bool)
    for i0, i1 in rr:
        m[max(i0 - pad, 0) : i1 + pad + 1] = True
    return m


def t14_h(rp, a, inc):
    """Total transit duration (h), circular orbit."""
    b = a * np.cos(np.radians(inc))
    return PER / np.pi * np.arcsin(np.sqrt((1 + rp) ** 2 - b**2) / (a * np.sin(np.radians(inc)))) * 24


def t23_h(rp, a, inc):
    """Full-depth (second to third contact) duration (h), circular orbit."""
    b = a * np.cos(np.radians(inc))
    return PER / np.pi * np.arcsin(np.sqrt((1 - rp) ** 2 - b**2) / (a * np.sin(np.radians(inc)))) * 24


def edges(t, i0, i1):
    """Window edges halfway between integrations, in BMJD_TDB."""
    lo = 0.5 * (t[i0 - 1] + t[i0]) if i0 > 0 else t[i0]
    hi = 0.5 * (t[i1] + t[i1 + 1]) if i1 < len(t) - 1 else t[i1]
    return lo, hi


def fmt(t, rr, tm):
    """Runs as 'i0-i1 (+h..+h)' relative to tm."""
    return ", ".join(f"{a}-{b} ({(t[a] - tm) * 24:+.3f}..{(t[b] - tm) * 24:+.3f} h)" for a, b in rr) or "none"


rows = []
lcs = load()
final = {}
for name, visit, t, f, e, ks, base in lcs:
    keep0 = np.zeros(len(t), bool)
    keep0[ks] = True
    cad = np.median(np.diff(t)) * 86400
    tc = T0 + round((t.mean() - T0) / PER) * PER
    print(
        f"\n== {name} ({visit}): {len(t)} integrations, cadence {cad:.3f} s, fitted {keep0.sum()} "
        f"(indices {ks.start}-{ks.stop - 1}), baseline {base}; record-ephemeris tc {tc:.6f} BMJD_TDB"
    )
    pad = int(round(PAD_S / cad))
    for free in (True, False):
        orbit = "free" if free else "fixed"
        rr = []
        pv = None
        for it in range(
            2
        ):  # fit 0: the seed; fit 1: the seed runs (+pad) masked, the final runs; refit starts at fit 0
            keep = keep0 & ~runmask(len(t), rr, pad)
            par, mod, pv = fit(t, f, e, keep, tc, base, free, pv)
            res = f - mod
            T14 = t14_h(par["rp"], par["a"], par["inc"]) / 24
            inside = keep0 & (np.abs(t - par["tm"]) < T14 / 2)
            oot = keep0 & (np.abs(t - par["tm"]) > T14 / 2 + OOT_D)
            s = gaussian_filter1d(res, SIG_MAIN / cad)
            so = np.std(s[oot])
            si = np.std(s[inside & ~runmask(len(t), rr, pad)])  # the old rule's scatter, printed for comparison only
            white = np.std(res[keep]) / np.sqrt(2 * np.sqrt(np.pi) * SIG_MAIN / cad)  # white noise after the filter
            rr = runs(s, inside, K_MAIN * so)
            print(
                f"  {orbit} orbit, fit {it}: tm {par['tm']:.6f} ({(par['tm'] - tc) * 86400:+.0f} s from tc) "
                f"a {par['a']:.2f} inc {par['inc']:.2f} rp {par['rp']:.4f}; rms {np.std(res[keep]) * 1e6:.0f} ppm; "
                f"smoothed scatter out of transit {so * 1e6:.1f} ({oot.sum()} pts; in transit {si * 1e6:.1f}, white "
                f"{white * 1e6:.1f}) ppm; runs above {K_MAIN * so * 1e6:.0f} ppm: {fmt(t, rr, par['tm'])}"
            )
        final[(name, orbit)] = dict(t=t, tm=par["tm"], T14=T14, inside=inside, so=so, cad=cad, rr=rr)
        for sig in SIG_S:
            ss = gaussian_filter1d(res, sig / cad)
            sgs = np.std(ss[oot])
            for k in KS:
                for i0, i1 in runs(ss, inside, k * sgs):
                    lo, hi = edges(t, i0, i1)
                    rows.append(
                        dict(
                            lc=name,
                            visit=visit,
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
df.to_csv(OUT + "/results.csv", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
pd.set_option("display.max_rows", 500)
print("\nResidual runs (every light curve x orbit x filter width x threshold; h relative to the fitted tm):")
print(
    df[
        [
            "lc",
            "orbit",
            "sigma_s",
            "k",
            "scatter_oot_ppm",
            "i0",
            "i1",
            "n_int",
            "start_h",
            "end_h",
            "length_min",
            "peak_ppm",
            "mean_raw_ppm",
        ]
    ]
    .round(3)
    .to_string()
)

# B. fleck footprint, as Eureka! 1.4 evaluates it
print("\n== Fleck footprint of the record's fixed spots (Eureka! 1.4 convention) ==")
fp_rows = []
for visit, (name, _, t, *_rest) in zip(["F444W", "MIRI"], [lcs[0], lcs[2]]):
    S = SPOTS[visit]
    tc = T0 + round((t.mean() - T0) / PER) * PER
    tt = np.arange(tc - 0.06, tc + 0.06, FINE_S / 86400)
    pl = batman.TransitParams()
    pl.t0, pl.per, pl.rp, pl.a, pl.inc, pl.ecc, pl.w = tc, PER, S["rp"], A_RS, INC, 0.0, 90.0
    pl.u, pl.limb_dark = [0.1, 0.2], "quadratic"  # the footprint does not depend on limb darkening
    star = fleck.Star(spot_contrast=S["con"], u_ld=pl.u, rotation_period=SPOT_ROT_D)
    rot_deg = 360 * (tc / SPOT_ROT_D % 1)
    print(
        f"{visit}: tc {tc:.6f}; Eureka!'s 3650000 d rotation turns the spots {rot_deg:.2f} deg at this epoch; "
        f"T14 {t14_h(S['rp'], A_RS, INC):.4f} h (rp {S['rp']}); spot contrast {S['con']:.4f}, {S['con_src']}"
    )

    def lc(sp):
        """Fleck light curve of the record's spots at parameters sp."""
        sp = np.array(sp)
        return star.light_curve(
            sp[:, 2:3] * u.deg, sp[:, 1:2] * u.deg, sp[:, 0:1], 90 * u.deg, planet=pl, times=tt, fast=True
        ).flatten()

    bare = batman.TransitModel(pl, tt).light_curve(pl)
    union = np.zeros(len(tt), bool)
    for j, sp in enumerate(S["spots"] + [None]):
        sel = S["spots"] if sp is None else [sp]
        L = lc(sel)
        d = L - (
            bare - (1 - L[0])
        )  # occulted-spot signal: spotted model less the spotless one, same out-of-transit level
        on = d > 1e-9
        if sp is not None:
            union |= on
        if not on.any():
            print(f"  spot {j}: never overlapped")
            continue
        lab = "all three" if sp is None else f"spot {j} (rad {sp[0]:.4f}, lat {sp[1]:.2f}, lon {sp[2]:.2f})"
        i = np.flatnonzero(on)
        gaps = np.flatnonzero(np.diff(i) > 1)
        segs = list(zip(np.r_[i[0], i[gaps + 1]], np.r_[i[gaps], i[-1]]))
        for a, b in segs:
            fp_rows.append(
                dict(
                    visit=visit,
                    spot=lab,
                    start_bmjd=tt[a],
                    end_bmjd=tt[b],
                    start_h=(tt[a] - tc) * 24,
                    end_h=(tt[b] - tc) * 24,
                    length_min=(tt[b] - tt[a]) * 1440,
                    peak_ppm=d[a : b + 1].max() * 1e6,
                )
            )
            print(
                f"  {lab}: {(tt[a] - tc) * 24:+.3f} to {(tt[b] - tc) * 24:+.3f} h after tc, BMJD_TDB "
                f"{tt[a]:.6f}-{tt[b]:.6f}, {(tt[b] - tt[a]) * 1440:.1f} min, peak {d[a : b + 1].max() * 1e6:.0f} ppm"
            )
    half = t14_h(S["rp"], A_RS, INC) / 2
    print(
        f"  footprint covers {union.sum() * FINE_S / 3600:.3f} h of the {2 * half:.3f} h transit "
        f"({union.sum() * FINE_S / 3600 / (2 * half) * 100:.0f} %); egress starts at "
        f"+{t23_h(S['rp'], A_RS, INC) / 2:.3f} h"
    )
    # Like for like with the residual rule: the noise-free fleck signal on the light curve's own time stamps, with the
    # record's white-light limb darkening, smoothed by the same 190 s filter and cut at the same 1.5 x the light curve's
    # out-of-transit scatter (each orbit's).
    pl.u = S["u_white"]
    star_w = fleck.Star(spot_contrast=S["con"], u_ld=pl.u, rotation_period=SPOT_ROT_D)
    sp = np.array(S["spots"])
    for orbit in ("free", "fixed"):
        Fr = final[(name, orbit)]
        Lr = star_w.light_curve(
            sp[:, 2:3] * u.deg, sp[:, 1:2] * u.deg, sp[:, 0:1], 90 * u.deg, planet=pl, times=Fr["t"], fast=True
        ).flatten()
        dr = Lr - (batman.TransitModel(pl, Fr["t"]).light_curve(pl) - (1 - Lr[0]))
        sm = gaussian_filter1d(dr, SIG_MAIN / Fr["cad"])
        thr = K_MAIN * Fr["so"]
        print(
            f"  thresholded footprint ({name} time stamps, limb darkening {S['u_white']}, 190 s filter, cut "
            f"{thr * 1e6:.0f} ppm = 1.5 x the {orbit}-orbit out-of-transit scatter; smoothed peak "
            f"{sm.max() * 1e6:.0f} ppm): "
            + (
                "; ".join(
                    f"integrations {a}-{b}, {(edges(Fr['t'], a, b)[0] - tc) * 24:+.3f} to "
                    f"{(edges(Fr['t'], a, b)[1] - tc) * 24:+.3f} h after tc"
                    for a, b in runs(sm, Fr["inside"], thr)
                )
                or "none"
            )
        )
pd.DataFrame(fp_rows).to_csv(OUT + "/footprint.csv", index=False)

# The windows at the rule's width and threshold (190 s, 1.5x). F444W: the F210M runs, as the paper does (Sec. 3.5); the
# grism runs are printed as a cross-check (the two share their integrations: same count, time stamps within 0.2 s).
# MIRI: its own light curve.
print(f"\n== Windows at {SIG_MAIN:.0f} s, {K_MAIN}x (edges halfway between integrations) ==")
for visit, name, check, rp in (("F444W", "F210M_phot", "F444W_grism", 0.1708), ("MIRI", "MIRI_white", None, 0.17114)):
    win = {}
    for orbit in ("free", "fixed"):
        F = final[(name, orbit)]
        t, tm, T14 = F["t"], F["tm"], F["T14"] * 24
        win[orbit] = F["rr"]
        print(f"{visit} from {name}, {orbit} orbit (tm {tm:.6f} BMJD_TDB):")
        for i0, i1 in F["rr"]:
            lo, hi = edges(t, i0, i1)
            print(
                f"  integrations {i0}-{i1} ({i1 - i0 + 1}), BMJD_TDB {lo:.6f}-{hi:.6f}, "
                f"{(lo - tm) * 24:+.3f} to {(hi - tm) * 24:+.3f} h after tm, {(hi - lo) * 1440:.1f} min = "
                f"{(hi - lo) * 24 / T14 * 100:.0f} % of T14 {T14:.3f} h; egress starts at "
                f"+{t23_h(rp, A_RS, INC) / 2:.3f} h"
            )
        if not F["rr"]:
            print("  none")
        if check is not None:
            C = final[(check, orbit)]
            print(f"  cross-check, {check} runs: {fmt(C['t'], C['rr'], tm)} (h after the {name} tm)")
    same = len(win["free"]) == len(win["fixed"]) and all(
        abs(p[0] - q[0]) <= 1 and abs(p[1] - q[1]) <= 1 for p, q in zip(win["free"], win["fixed"])
    )
    print(
        f"{visit} free and fixed orbit: "
        + ("every edge within one integration" if same else "differ by more than one integration (or a run)")
    )
