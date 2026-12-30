"""Least-squares fits of WASP-39b MIRI LRS channel light curves (ours and the published record's) with one model.

Model: c0 (1 + c1 dt) (1 + r0 exp(-r1 (t - t_first))) batman_transit(rp, u1, u2), orbit fixed. This is the
driver's Stage 5 family (polynomial x expramp x batman); with c0, c1, r0 free their parametrisation does not
change the depth. Imported by the experiment scripts.
"""

import glob
from pathlib import Path

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

P = str(Path(__file__).resolve().parents[4]) + "/"
TOP = P + "data/inhouse_reductions/WASP-39b_MIRI_LRS/"
S4 = glob.glob(TOP + "mirimage/Stage4_pub/S4_*/ap5_bg11/")[0]
Z = P + "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
LCD = Z + "Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/"
BJD = 2400000.5
PER = 4.0552941
ORB = dict(t0=59989.820825905656, a=11.365504995743262, inc=87.72912793975846)  # orbit.json
NCLIP = 9  # manual_clip [[0, 9]]


def ours():
    """Our Stage 4 pub light curves: time (BMJD), flux, err (20 x n), keep mask, our quad LD (20 x 2)."""
    f = glob.glob(S4 + "*LCData.h5")[0]
    with h5py.File(f) as h:
        t = h["time"][()].astype(float)
        d, e, m = h["data"][()], h["err"][()], h["mask"][()].astype(bool)
        ld = h["exotic-ld_quad"][()]
        extra = {k: h[k][()] for k in ("skylev", "centroid_y", "centroid_sy", "wave_low", "wave_hi")}
    keep = np.logical_not(m) & np.isfinite(d) & np.isfinite(e)
    keep[:, :NCLIP] = False
    return t, d, e, keep, ld, extra


def record(name="Eureka!", nchan=20):
    """The record's spectroscopic light curves (first nchan channels): time (BMJD), flux, err, keep."""
    with h5py.File(LCD + f"{name}_reduction-spectroscopic-light-curves.h5") as h:
        t = h["time"][()] - BJD
        d = np.array([h[f"f_{i:04d}"][()] for i in range(nchan)])
        e = np.array([h[f"fe_{i:04d}"][()] for i in range(nchan)])
        mod = np.array([h[f"model_{i:04d}"][()] for i in range(nchan)]) if f"model_0000" in h else None
    keep = np.isfinite(d) & np.isfinite(e)
    return t, d, e, keep, mod


def kipping_to_quad(q1, q2):
    """Convert Kipping (q1, q2) limb-darkening coefficients to quadratic (u1, u2)."""
    s = np.sqrt(q1)
    return 2 * s * q2, s * (1 - 2 * q2)


def record_ld(nchan=20):
    """The record's Kipping (q1, q2) table as quadratic (u1, u2), first nchan rows."""
    q = np.loadtxt(Z + "Eureka!_ECF_files/WASP39b_KippingLD_spectra.txt")[:nchan]
    return np.column_stack(kipping_to_quad(q[:, 0], q[:, 1]))


class Fitter:
    """Least-squares fitter of one light curve with a batman transit model on fixed time stamps."""

    def __init__(self, t, orb=ORB, per=PER):
        """Set up the batman transit model for times t with orbit orb and period per."""
        self.t = t
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.rp, self.p.a, self.p.inc = orb["t0"], per, 0.145, orb["a"], orb["inc"]
        self.p.ecc, self.p.w, self.p.limb_dark, self.p.u = 0.0, 90.0, "quadratic", [0.1, 0.1]
        self.m = batman.TransitModel(self.p, t)

    def transit(self, rp, u):
        """Return the batman transit light curve for radius ratio rp and quadratic LD u."""
        self.p.rp, self.p.u = rp, list(u)
        return self.m.light_curve(self.p)

    def fit(
        self,
        f,
        e,
        keep,
        u,
        ld_free=False,
        ld_sigma=0.1,
        ramp=True,
        r1_bounds=(5.0, 100.0),
        tmin=None,
        r1_fixed=None,
        regs=(),
        rp_fixed=None,
    ):
        """Return dict(rp, depth_ppm, ...). tmin: drop points before this BMJD (ramp test)."""
        k = keep.copy()
        if tmin is not None:
            k &= self.t >= tmin
        t, y, s = self.t, f / np.nanmedian(f[k]), e / np.nanmedian(f[k])
        tf = t[k][0]
        dt = t - t.mean()
        u0 = np.asarray(u, float)

        def model(x):
            rp, c0, c1 = x[:3]
            i = 3
            uu = u0
            if ld_free:
                uu = x[i : i + 2]
                i += 2
            r = 1.0
            if ramp:
                r0 = x[i]
                r1 = r1_fixed if r1_fixed is not None else x[i + 1]
                r = 1 + r0 * np.exp(-r1 * (t - tf))
            sysm = 1.0
            for j, reg in enumerate(regs):
                sysm = sysm * (1 + x[nbase + j] * reg)
            return c0 * (1 + c1 * dt) * r * sysm * self.transit(rp, uu)

        def res(x):
            out = (y - model(x))[k] / s[k]
            if ld_free:
                out = np.concatenate([out, (x[3:5] - u0) / ld_sigma])
            return out

        x0, lo, hi = [0.145, 1.0, 0.0], [0.05, 0.5, -1.0], [0.3, 1.5, 1.0]
        if ld_free:
            x0 += list(u0)
            lo += [-1.0, -1.0]
            hi += [2.0, 2.0]
        if ramp:
            x0 += [0.004]
            lo += [-0.05]
            hi += [0.05]
            if r1_fixed is None:
                x0 += [30.0]
                lo += [r1_bounds[0]]
                hi += [r1_bounds[1]]
        if rp_fixed is not None:
            x0[0], lo[0], hi[0] = rp_fixed, rp_fixed - 1e-10, rp_fixed + 1e-10
        nbase = len(x0)
        x0 += [0.0] * len(regs)
        lo += [-10.0] * len(regs)
        hi += [10.0] * len(regs)
        best = None
        starts = [30.0, 10.0, 80.0] if (ramp and r1_fixed is None) else [None]
        for r1s in starts:
            xs = list(x0)
            if r1s is not None:
                xs[nbase - 1] = min(max(r1s, r1_bounds[0] * 1.001), r1_bounds[1] * 0.999)
            sol = least_squares(res, xs, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
            if best is None or sol.cost < best.cost:
                best = sol
        x = best.x
        J = best.jac
        try:
            cov = np.linalg.inv(J.T @ J)
            chi2r = 2 * best.cost / max(k.sum() - len(x), 1)
            erp = np.sqrt(cov[0, 0] * chi2r)
        except np.linalg.LinAlgError:
            erp = np.nan
        out = dict(
            rp=x[0],
            depth=x[0] ** 2 * 1e6,
            edepth=2 * x[0] * erp * 1e6,
            chi2=2 * best.cost,
            n=int(k.sum()),
            x=x,
            model=model(x),
            y=y,
            keep=k,
        )
        if ramp:
            out["r0"] = x[3 + 2 * ld_free]
            out["r1"] = r1_fixed if r1_fixed is not None else x[4 + 2 * ld_free]
        return out
