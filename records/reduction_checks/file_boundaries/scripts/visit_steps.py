"""Steps at raw-file boundaries in the residuals of finished NIRSpec visits, and what such a step does to a depth.

usage: visit_steps.py PLANET:DET [PLANET:DET ...]
For each detector of a visit: the boundaries (from segments.py), the white-light Stage 5 residuals, and the step
across each boundary (mean of EDGE integrations after minus before). The null is the same step at every position
at least EDGE integrations from a boundary and from ingress and egress; z is the step over the null's rms. The same
is done for every spectroscopic channel of the science Stage 5 (median |z| over channels at a boundary against the
null's median |z|). The depth change from a unit step at the boundary is the least-squares coefficient of the
transit shape when the step is fitted by transit shape, constant and slope on the visit's kept times.
"""

import os
import pathlib
import re
import sys

import h5py
import numpy as np
from astropy.table import Table

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from segments import ROOT, sizes  # noqa: E402

EDGE = int(os.environ.get("EDGE", "20"))  # integrations each side of a boundary
STACK = []  # (planet, z, null rms) of every segment boundary; TOI-1130b files are separate exposures


def table(path: pathlib.Path) -> Table:
    """Read an ECSV table."""
    return Table.read(path, format="ascii.ecsv")


def offset(folder: pathlib.Path) -> float:
    """The time offset of a Stage 5 fit, from its parameter file."""
    text = (folder / "S5_fit_par.epf").read_text()
    return float(re.search(r"^time_offset\s+([0-9.eE+-]+)", text, re.M).group(1))


def steps(time, resid, bounds_t, dt, exclude):
    """Return the step at each boundary time and the null steps, both in the residual's units."""

    def step(t):
        after = (time >= t) & (time < t + EDGE * dt)
        before = (time < t) & (time >= t - EDGE * dt)
        if after.sum() < EDGE // 2 or before.sum() < EDGE // 2:
            return np.nan
        return resid[after].mean() - resid[before].mean()

    at = np.array([step(t) for t in bounds_t])
    null = []
    for i in range(EDGE, time.size - EDGE):
        t = 0.5 * (time[i - 1] + time[i])
        if np.min(np.abs(bounds_t - t)) < EDGE * dt or np.any(np.abs(exclude - t) < EDGE * dt):
            continue
        null.append(step(t))
    return at, np.array(null)


def unit_step_depth(time, dip, t_b):
    """Depth change, in units of the step, when a unit step at t_b is fitted by -depth x dip + constant + slope.

    dip is the transit shape scaled to 1 at the deepest point; a positive result means the step deepens the transit.
    """
    design = np.column_stack([-dip, np.ones_like(time), time - time.mean()])
    coef, *_ = np.linalg.lstsq(design, (time >= t_b).astype(float), rcond=None)
    return coef[0]


for item in sys.argv[1:]:
    planet, det = item.split(":")
    sz = sizes(planet, det)
    s3 = sorted((ROOT / planet / det / "Stage3").glob("S3_*/ap*/*SpecData.h5"))[-1]
    with h5py.File(s3, "r") as f:
        t_all = np.asarray(f["time"][:], float)
    idx = np.cumsum(sz)[:-1]
    dt = np.median(np.diff(t_all))
    bounds_t = 0.5 * (t_all[idx - 1] + t_all[idx])
    wfolder = sorted((ROOT / planet / det / "Stage5_white").glob("S5_*/ap*"))[-1]
    w = table(sorted(wfolder.glob("*Table_Save_white.txt"))[0])
    time = np.asarray(w["time"]) + offset(wfolder)
    resid = np.asarray(w["residuals"]) / np.asarray(w["polynomial"])
    astro = np.asarray(w["astrophysical model"])
    depth_white = 1 - astro.min()
    # first and fourth contact, and second and third (where the dip stops deepening fast): windows avoid them
    deep = (1 - astro) > 0.9 * depth_white
    contact = time[np.r_[False, (np.diff((astro < 1).astype(int)) != 0) | (np.diff(deep.astype(int)) != 0)]]
    at, null = steps(time, resid, bounds_t, dt, contact)
    floor = np.std(resid) * np.sqrt(2 / EDGE)  # white-noise floor: too few independent null windows can undercut it
    sd = max(np.nanstd(null), floor)
    dip = (1 - astro) / depth_white
    print(
        f"\n{planet} {det}: files {sz}, cadence {dt * 86400:.1f} s, white residual rms {np.std(resid) * 1e6:.0f} ppm,"
        f" white depth {depth_white * 1e6:.0f} ppm, "
        f"null step rms {np.nanstd(null) * 1e6:.1f} ppm "
        f"({null.size} positions, about {null.size // (2 * EDGE)} independent), "
        f"white floor {floor * 1e6:.1f}, used {sd * 1e6:.1f}"
    )
    for k, (i, t_b) in enumerate(zip(idx, bounds_t)):
        d = unit_step_depth(time, dip, t_b)
        where = "in transit" if np.interp(t_b, time, astro) < 1 else "out of transit"
        if planet != "TOI-1130b":
            STACK.append((planet, at[k] / sd, sd))
        print(
            f"  boundary at integration {i} ({where}): white step {at[k] * 1e6:+7.1f} ppm, z {at[k] / sd:+5.2f};"
            f" a step of 10 ppm here moves the depth by {10 * d:+.1f} ppm"
        )

    # spectroscopic channels
    zs_at, zs_null, steps_at = [], [], []
    for f in sorted((ROOT / planet / det / "Stage5_sci").glob("chunk*/S5_*/ap*/*Table_Save_ch*.txt")):
        c = table(f)
        ct = np.asarray(c["time"]) + offset(f.parent)
        cr = np.asarray(c["residuals"]) / np.asarray(c["polynomial"])
        a, n = steps(ct, cr, bounds_t, dt, contact)
        s = np.nanstd(n)
        zs_at.append(a / s)
        zs_null.append(np.nanmedian(np.abs(n / s)))
        steps_at.append(a)
    if zs_at:
        zs_at, steps_at = np.array(zs_at), np.array(steps_at)
        print(
            f"  {len(zs_null)} channels: median |z| at each boundary "
            + ", ".join(f"{np.nanmedian(np.abs(zs_at[:, k])):.2f}" for k in range(zs_at.shape[1]))
            + f"; null median |z| {np.nanmedian(zs_null):.2f} (0.67 for a normal null)"
        )
        print(
            "  channel-mean step at each boundary (ppm): "
            + ", ".join(f"{np.nanmean(steps_at[:, k]) * 1e6:+.1f}" for k in range(zs_at.shape[1]))
        )

if STACK:
    from scipy import stats

    STACK = [x for x in STACK if np.isfinite(x[1]) and np.isfinite(x[2])]
    z = np.array([x[1] for x in STACK])
    sd = np.array([x[2] for x in STACK])
    chi2, n = float(np.sum(z**2)), z.size
    lo = stats.chi2.ppf(0.05, n)
    extra = np.sqrt(max(0.0, chi2 / lo - 1)) * np.median(sd)
    print(
        f"\nstack of {n} segment boundaries (TOI-1130b left out): "
        f"sum z^2 {chi2:.1f} for {n} (p {stats.chi2.sf(chi2, n):.2f});"
        f" mean z {z.mean():+.2f} +- {1 / np.sqrt(n):.2f}; median null rms {np.median(sd) * 1e6:.1f} ppm;"
        f" 95 % upper limit on an extra boundary step rms {extra * 1e6:.1f} ppm"
    )
