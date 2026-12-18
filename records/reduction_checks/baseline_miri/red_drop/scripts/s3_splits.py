"""The WASP-39b step from our Stage 3 spectra, split by time (visit halves, odd/even integrations, segments), and the
step at matched counts per pixel in HAT-P-12b and WASP-80b.

Fit setup as the first trace (lcfit.py): fixed orbit and LD, first 144 s cut, linear
baseline, exponential ramp at the white r1 with its origin at the first integration. Contrast = inverse-variance mean
of the 0.25 um bins in 10-11 um minus that in 9-10 um. Writes logs/s3_splits.csv.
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

OUT = str(Path(__file__).resolve().parents[1] / "logs")


def load(key, path=None):
    """Our Stage 3 optimal spectra of one visit (or the file at `path`), masked values filled; wavelengths, times, x."""
    fn = (
        path
        or glob.glob(
            f"{PAPER}/data/inhouse_reductions/{VISITS[key]['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"
        )[0]
    )
    with h5py.File(fn, "r") as f:
        op = f["optspec"][:].astype(float)
        mk = f["optmask"][:].astype(bool)
        w = f["wave_1d"][:].astype(float)
        t = f["time"][:].astype(float)
        x = f["x"][:].astype(int)
    op[mk] = np.nan
    white = np.nansum(op[:, (w > 5) & (w < 10)], 1)
    white /= np.nanmedian(white)
    fill = np.nanmedian(op, 0)[None, :] * white[:, None]
    return np.where(np.isfinite(op), op, fill), w, t, x


class Fit:
    """Depth fit on the integrations in `sel` (boolean over the full series)."""

    def __init__(self, t, key, sel, ramp=True):
        o = orbit(key)
        keep = sel & ((t - t[0]) * 86400 >= TRIM_S - 1e-6)
        for a, b in o["spots"]:
            keep &= ~((t >= a) & (t <= b))
        self.keep = keep
        tt = t[keep]
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc = o["t0"], o["per"], o["rp"], o["a"], o["inc"]
        p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(U_FIXED), "quadratic"
        self.p, self.m, self.tt = p, batman.TransitModel(p, tt), tt
        tm = tt - tt.mean()
        cols = [np.ones_like(tm), tm]
        if ramp and o["r1"] is not None:
            cols.append(np.exp(-o["r1"] * (tt - t[0])))
        self.A = np.vstack(cols).T

    def chi2(self, rp, f, w):
        """Chi-square of the transit with radius ratio `rp` against flux `f` on points `w`, and the fitted model."""
        self.p.rp = rp
        A = self.A * self.m.light_curve(self.p)[:, None]
        c, *_ = np.linalg.lstsq(A[w], f[w], rcond=None)
        r = f[w] - A[w] @ c
        return float(r @ r), A @ c

    def fit(self, flux, clip=5.0):
        """Depth (ppm) and its error for one light curve, with a sigma clip."""
        f = np.asarray(flux, float)[self.keep]
        f = f / np.nanmedian(f)
        w = np.isfinite(f)
        for _ in range(3):
            rp = minimize_scalar(
                lambda r: self.chi2(r, f, w)[0], bounds=(0.05, 0.25), method="bounded", options=dict(xatol=1e-7)
            ).x
            r = f - self.chi2(rp, f, w)[1]
            s = 1.4826 * np.nanmedian(np.abs(r[w] - np.nanmedian(r[w])))
            nw = np.isfinite(f) & (np.abs(r) < clip * s)
            if (nw == w).all():
                break
            w = nw
        sig2 = np.nanvar(r[w])
        h = 2e-4
        curv = (self.chi2(rp + h, f, w)[0] + self.chi2(rp - h, f, w)[0] - 2 * self.chi2(rp, f, w)[0]) / h**2 / sig2
        return rp**2 * 1e6, 2 * rp * np.sqrt(2.0 / curv) * 1e6

    def fit_free_r1(self, flux, t0, grid=np.geomspace(5, 100, 40)):
        """r1 profiled over the survey's U(5, 100) per day (as freer1.py)."""
        base = self.A.copy()
        best = None
        f = np.asarray(flux, float)[self.keep]
        f = f / np.nanmedian(f)
        for r1 in grid:
            self.A = np.column_stack([base[:, 0], base[:, 1], np.exp(-r1 * (self.tt - t0))])
            d, e = self.fit(flux)
            chi = self.chi2(np.sqrt(d / 1e6), f, np.isfinite(f))[0]
            if best is None or chi < best[0]:
                best = (chi, d, e, r1)
        self.A = base
        return best[1], best[2]


def wmean(d, e):
    """Inverse-variance mean and its error."""
    d, e = np.asarray(d), np.asarray(e)
    ww = 1 / e**2
    return (d * ww).sum() / ww.sum(), ww.sum() ** -0.5


def contrast(opf, w, fitter, blue=(9.0, 10.0), red=(10.0, 11.0), width=0.25):
    """Blue and red mean depths (ppm, with errors), red minus blue, and its error."""
    out = {}
    for name, (lo, hi) in (("blue", blue), ("red", red)):
        dd, ee = [], []
        for a in np.arange(lo, hi - 1e-9, width):
            s = (w >= a) & (w < a + width)
            d, e = fitter.fit(opf[:, s].sum(1))
            dd.append(d)
            ee.append(e)
        out[name] = wmean(dd, ee)
    diff = out["red"][0] - out["blue"][0]
    return out["blue"], out["red"], diff, np.hypot(out["red"][1], out["blue"][1])


if __name__ == "__main__":
    rows = []
    opf, w, t, x = load("W39")
    n = len(t)
    o = orbit("W39")
    idx = np.arange(n)
    seg_edges = np.linspace(0, n, 4).astype(int)
    splits = {
        "all": (np.ones(n, bool), True),
        "first half (t < T0)": (t < o["t0"], True),
        "second half (t >= T0)": (t >= o["t0"], False),
        "odd integrations": (idx % 2 == 1, True),
        "even integrations": (idx % 2 == 0, True),
        "cut first 300 ints": (idx >= 300, False),
    }
    print("A. WASP-39b, 10-11 minus 9-10 um (0.25 um bins, inverse-variance means)")
    for name, (sel, ramp) in splits.items():
        fz = Fit(t, "W39", sel, ramp=ramp)
        b, r, d, e = contrast(opf, w, fz)
        b2, r2, d2, e2 = contrast(opf, w, fz, red=(10.0, 10.5))
        rows.append(("W39", name, b[0], b[1], r[0], r[1], d, e, d2, e2))
        print(
            f"  {name:24s} 9-10 {b[0]:7.0f}+-{b[1]:4.0f}  10-11 {r[0]:7.0f}+-{r[1]:4.0f}  "
            f"diff {d:6.0f}+-{e:4.0f} ({d / e:+.1f} err);"
            f"  10.0-10.5 minus 9-10 {d2:6.0f}+-{e2:4.0f}",
            flush=True,
        )
    # odd minus even and half minus half, as differences of the step
    a = {r[1]: r for r in rows}
    for p, q in (("odd integrations", "even integrations"), ("first half (t < T0)", "second half (t >= T0)")):
        dd = a[p][6] - a[q][6]
        print(f"  step({p}) - step({q}) = {dd:.0f} +- {np.hypot(a[p][7], a[q][7]):.0f} (errors treated as independent)")

    # B. step at matched counts per pixel: rows of each visit where the brightest pixel has the DN per integration of
    # WASP-39b row 242 (logs/counts.csv)
    import csv

    cnt = list(csv.DictReader(open(f"{OUT}/counts.csv")))
    ref = [float(r["total_dn_per_int"]) for r in cnt if r["visit"] == "W39" and int(r["row"]) == 242][0]
    refg = [float(r["total_dn_per_group"]) for r in cnt if r["visit"] == "W39" and int(r["row"]) == 242][0]
    print(
        f"\nB. 12 rows blue of the matched row minus the 12 rows red of it (row block depths); "
        f"W39 row 242 has {ref:.0f} DN/int "
        "(star + background) at its brightest pixel"
    )
    for key in ("W39", "H12", "W80"):
        rr = [r for r in cnt if r["visit"] == key]
        rows_k = np.array([int(r["row"]) for r in rr])
        dn = np.array([float(r["total_dn_per_int"]) for r in rr])
        sel = (rows_k > 150) & (rows_k < 330)
        m = rows_k[sel][np.argmin(np.abs(dn[sel] - ref))]
        dng = np.array([float(r["total_dn_per_group"]) for r in rr])
        mg = rows_k[sel][np.argmin(np.abs(dng[sel] - refg))]
        print(f"  {key}: matched row per integration {m}, per group {mg} (W39 row 242: {refg:.1f} DN/group)")
        if key != "W39":
            opf, w, t, x = load(key)
        fz = Fit(t, key, np.ones(len(t), bool))
        for mm, lab, fr in (
            (m, "matched", False),
            (242, "row 242", False),
            (m, "matched, free r1", True),
            (242, "row 242, free r1", True),
            (mg, "group-matched", False),
            (mg, "group-matched, free r1", True),
        ):
            res = []
            for lo_r, hi_r in ((mm + 1, mm + 12), (mm - 11, mm)):  # blue block (higher rows), red block
                s = (x >= lo_r) & (x <= hi_r)
                res.append(fz.fit_free_r1(opf[:, s].sum(1), t[0]) if fr else fz.fit(opf[:, s].sum(1)))
            dd = res[1][0] - res[0][0]
            ee = np.hypot(res[0][1], res[1][1])
            wl = w[x == mm][0]
            rows.append(
                (
                    key,
                    f"rows {mm - 11}-{mm} minus {mm + 1}-{mm + 12} ({lab})",
                    res[0][0],
                    res[0][1],
                    res[1][0],
                    res[1][1],
                    dd,
                    ee,
                    np.nan,
                    np.nan,
                )
            )
            print(
                f"  {key} {lab:8s} row {mm} ({wl:.2f} um): blue block {res[0][0]:7.0f}+-{res[0][1]:4.0f}  red block "
                f"{res[1][0]:7.0f}+-{res[1][1]:4.0f}  "
                f"red minus blue {dd:6.0f}+-{ee:4.0f} = {dd / res[0][0] * 100:+.2f} % of depth",
                flush=True,
            )
    with open(f"{OUT}/s3_splits.csv", "w") as fo:
        fo.write("visit,split,blue_ppm,blue_err,red_ppm,red_err,red_minus_blue,err,red105_minus_blue,err105\n")
        for r in rows:
            fo.write(",".join(str(v) if isinstance(v, str) else f"{v:.1f}" for v in r) + "\n")
