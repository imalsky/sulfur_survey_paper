"""Red-over-blue ratio light curves and baseline-model sensitivity of the red depths (our Stage 3, three visits).

ratio = flux(10-11 um) / flux(9-10 um), each normalised; binned to 20 min and printed with the transit phase.
Then the 9-10, 10-11 and 11-12 um depths under five baseline models, and with the same rows' background light
curve added as a regressor.
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
import batman
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, VISITS, U_FIXED, TRIM_S, orbit  # noqa: E402


def load(key):
    """Stage 3 optimal spectrum, skylev and times of a visit, masked pixels filled from the row median."""
    v = VISITS[key]
    fn = glob.glob(f"{PAPER}/data/inhouse_reductions/{v['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]
    with h5py.File(fn, "r") as f:
        op = f["optspec"][:].astype(float)
        mk = f["optmask"][:].astype(bool)
        sk = f["skylev"][:].astype(float)
        w = f["wave_1d"][:].astype(float)
        t = f["time"][:].astype(float)
    op[mk] = np.nan
    white = np.nansum(op[:, (w > 5) & (w < 10)], 1)
    white /= np.nanmedian(white)
    op = np.where(np.isfinite(op), op, np.nanmedian(op, 0)[None, :] * white[:, None])
    return t, w, op, sk


def depth(t, f, o, cols, keep):
    """Depth (ppm) and error with the baseline regressors cols on the kept times, 5-sigma clipped."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc = o["t0"], o["per"], o["rp"], o["a"], o["inc"]
    p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(U_FIXED), "quadratic"
    tt, ff = t[keep], f[keep] / np.nanmedian(f[keep])
    A0 = np.vstack([c[keep] for c in cols]).T
    m = batman.TransitModel(p, tt)
    w = np.ones(len(tt), bool)

    def chi(rp, ret=False):
        p.rp = rp
        tr = m.light_curve(p)
        A = A0 * tr[:, None]
        c, *_ = np.linalg.lstsq(A[w], ff[w], rcond=None)
        r = ff - A @ c
        return (r, c) if ret else float(r[w] @ r[w])

    for _ in range(3):
        rp = minimize_scalar(chi, bounds=(0.05, 0.25), method="bounded", options=dict(xatol=1e-7)).x
        r, _ = chi(rp, True)
        s = 1.4826 * np.median(np.abs(r[w]))
        w = np.abs(r) < 5 * s
    h = 2e-4
    curv = (chi(rp + h) + chi(rp - h) - 2 * chi(rp)) / h**2 / np.var(r[w])
    return rp**2 * 1e6, 2 * rp * np.sqrt(2 / curv) * 1e6


for key in VISITS:
    o = orbit(key)
    t, w, op, sk = load(key)
    keep = (t - t[0]) * 86400 >= TRIM_S - 1e-6
    for a, b in o["spots"]:
        keep &= ~((t >= a) & (t <= b))
    bands = {"9-10": (9, 10), "10-11": (10, 11), "11-12": (11, 12)}
    lc = {k: op[:, (w >= a) & (w < b)].sum(1) for k, (a, b) in bands.items()}
    bg = {k: sk[:, (w >= a) & (w < b)].sum(1) for k, (a, b) in bands.items()}
    print(f"===== {key}: ratio light curves (ppm, 20-min bins), normalised to the pre-transit median after minute 60")
    tm = (t - t[0]) * 1440
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc = o["t0"], o["per"], o["rp"], o["a"], o["inc"]
    p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(U_FIXED), "quadratic"
    intr = batman.TransitModel(p, t).light_curve(p) < 1
    pre = keep & (tm > 60) & ~intr & (t < o["t0"])
    r1 = lc["10-11"] / lc["9-10"]
    r2 = lc["11-12"] / lc["9-10"]
    b1 = bg["10-11"] / np.median(bg["10-11"][pre]) - 1
    r1 = r1 / np.median(r1[pre]) - 1
    r2 = r2 / np.median(r2[pre]) - 1
    for lo in np.arange(0, tm[-1], 20):
        s = keep & (tm >= lo) & (tm < lo + 20)
        if s.sum() < 5:
            continue
        ph = "in " if intr[s].mean() > 0.5 else "out"
        print(
            f"  t {lo:5.0f} min {ph}  (10-11)/(9-10) {np.mean(r1[s]) * 1e6:7.0f}  (11-12)/(9-10) "
            f"{np.mean(r2[s]) * 1e6:7.0f}"
            f"  bkg(10-11) {np.mean(b1[s]) * 1e6:7.0f}"
        )
    # baseline models
    tc = t - t.mean()
    ts = t - t[0]
    models = {
        "linear": [np.ones_like(t), tc],
        "exp r1 fixed + lin": [np.ones_like(t), tc] + ([np.exp(-o["r1"] * ts)] if o["r1"] else []),
        "quadratic": [np.ones_like(t), tc, tc**2],
        "cubic": [np.ones_like(t), tc, tc**2, tc**3],
        "exp + quadratic": [np.ones_like(t), tc, tc**2] + ([np.exp(-o["r1"] * ts)] if o["r1"] else []),
    }
    print(f"  depths (ppm) by baseline model, trim {TRIM_S:.0f} s; and with the first 60 min also removed (t60)")
    for name, cols in models.items():
        line = []
        for k in bands:
            d, e = depth(t, lc[k], o, cols, keep)
            line.append((d, e))
        line60 = []
        k60 = keep & (tm >= 60)
        for k in bands:
            d, e = depth(t, lc[k], o, cols, k60)
            line60.append((d, e))
        print(
            f"   {name:20s} "
            + "  ".join(f"{k} {d:6.0f}+-{e:3.0f}" for k, (d, e) in zip(bands, line))
            + f"  | drop {line[1][0] - line[0][0]:6.0f}  || t60 drop {line60[1][0] - line60[0][0]:6.0f}, "
            f"11-12 {line60[2][0] - line60[0][0]:6.0f}"
        )
    # background light curve of the same rows as a regressor (an additive term on the star light curve)
    line = []
    for k in bands:
        bb = bg[k] / np.median(bg[k]) - 1
        cols = models["exp r1 fixed + lin"] + [bb]
        d, e = depth(t, lc[k], o, cols, keep)
        line.append((d, e))
    print(
        f"   {'exp+lin + bkg LC':20s} "
        + "  ".join(f"{k} {d:6.0f}+-{e:3.0f}" for k, (d, e) in zip(bands, line))
        + f"  | drop {line[1][0] - line[0][0]:6.0f}"
    )
