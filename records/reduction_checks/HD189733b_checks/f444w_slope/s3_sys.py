"""Step 3: orbit, ramp, start trim and position terms, each as one toggle from the LSQ baseline.

usage: s3_sys.py [LCDATA_WITH_DRIFT]  (the second file adds x-position cases from Eureka!'s recordDrift)
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib  # noqa: E402
from fitlib import ORBIT, Fitter, bar_slope, fixed_slope, load  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "logs")
base = pd.read_csv(f"{OUT}/s1_baseline.csv")
ld = pd.read_csv(f"{OUT}/s2_ld.csv")
wave, sig, d0 = base.wave.to_numpy(), base.sigma_bar.to_numpy(), base.d_lsq.to_numpy()
u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()

A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)  # Zhang et al. 2025 Sec. 3, averaged over both filters
ORB_Z = {"t0": ORBIT["t0"], "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}
DT = 3.75 / 86400  # half of the 7.5 s between the two filters' transit times
print(
    "ours: a %.4f inc %.4f b %.4f; Zhang: a %.4f inc %.4f b %.4f"
    % (ORBIT["a"], ORBIT["inc"], ORBIT["a"] * np.cos(np.radians(ORBIT["inc"])), A_Z, ORB_Z["inc"], B_Z)
)

lc = load()
lc0 = None
fitlib_clip = fitlib.CLIP
fitlib.CLIP = 0
lc0 = load()  # no start trim
fitlib.CLIP = fitlib_clip
xdrift = None
if len(sys.argv) > 1:
    dd = xr.open_dataset(sys.argv[1])
    xdrift = dd.centroid_x.values[fitlib.CLIP :]
    print("drift x: std %.4f px, range %.4f to %.4f" % (np.nanstd(xdrift), np.nanmin(xdrift), np.nanmax(xdrift)))
    dd.close()


def run(name, data=lc, u=None, orbit=ORBIT, ramp=True, fit_u2=False, fix_r1=None, x=False, y=False, r1b=None):
    """Refit every bin with one change from the baseline and print the slope change."""
    d, e, r1 = [], [], []
    if r1b is not None:
        fitlib.R1_BOUNDS = r1b
    for i in range(len(wave)):
        F = Fitter(
            data["t"],
            data["flux"][i],
            data["err"][i],
            data["ld_quad"][i] if u is None else u[i],
            orbit=orbit,
            ramp=ramp,
            xpos=xdrift if x else None,
            ypos=data["ypos"] if y else None,
        )
        starts = fitlib.R1_STARTS if r1b is None else (1.0, 5.0, 20.0, 45.6, 100.0, 300.0, 1000.0)
        v = F.fit(fit_u2=fit_u2, fix_r1=fix_r1, r1_starts=starts)
        d.append(v["rp"] ** 2 * 1e6)
        e.append(2 * v["rp"] * v["rp_err"] * 1e6)
        r1.append(v.get("r1", np.nan))
    fitlib.R1_BOUNDS = (5.0, 100.0)
    d = np.array(d)
    sl = fixed_slope(wave, d - d0, sig)
    s = bar_slope(wave, d, base.e_emcee.to_numpy(), base.d_pub.to_numpy(), base.e_pub.to_numpy())
    print(
        f"{name:34s} delta mean {np.mean(d - d0):+7.1f} ppm, delta slope {sl:+7.2f} ppm/um ({sl / 8.5:+.2f} x 8.5); "
        f"bar slope {s['slope']:+6.1f} +- {s['slope_err_scaled']:.1f} = {s['n_sigma']:.2f}, "
        f"chi2dof {s['chi2dof']:.3f}; "
        f"r1 at bounds {int(np.sum(np.isclose(r1, fitlib.R1_BOUNDS[0]) | np.isclose(r1, fitlib.R1_BOUNDS[1])))}"
        f"; median err {np.median(e):.1f}",
        flush=True,
    )
    return d


res = {"wave": wave}
res["orbit_zhang"] = run("orbit a, b of Zhang", orbit=ORB_Z)
res["t0_plus"] = run("t0 + 3.75 s", orbit={**ORBIT, "t0": ORBIT["t0"] + DT})
res["t0_minus"] = run("t0 - 3.75 s", orbit={**ORBIT, "t0": ORBIT["t0"] - DT})
res["no_ramp"] = run("no ramp (linear only)", ramp=False)
res["r1_fixed_white"] = run("r1 fixed at white 45.57/day", fix_r1=45.567766660518586)
res["r1_wide"] = run("r1 bounds 1-1000/day", r1b=(1.0, 1000.0))
res["no_trim_ramp"] = run("no start trim, ramp free", data=lc0)
res["no_trim_ramp_wide"] = run("no start trim, r1 1-1000/day", data=lc0, r1b=(1.0, 1000.0))
res["ypos"] = run("+ y position (linear)", y=True)
if xdrift is not None:
    res["xpos"] = run("+ x position (linear, drift1d)", x=True)
    res["xypos"] = run("+ x and y position", x=True, y=True)
    res["zhang_like"] = run(
        "Zhang-like: Stagger u1, u2 free, orbit Z, x, y", u=u_stag, fit_u2=True, orbit=ORB_Z, x=True, y=True
    )
    lc0x = xdrift
res["zhang_like_noxy"] = run("Zhang-like w/o x,y: Stagger u1, u2 free, orbit Z", u=u_stag, fit_u2=True, orbit=ORB_Z)
res["zhang_like_notrim"] = run("Zhang-like w/o x,y, no trim", data=lc0, u=u_stag, fit_u2=True, orbit=ORB_Z)
pd.DataFrame(res).to_csv(f"{OUT}/s3_sys{'_x' if xdrift is not None else ''}.csv", index=False)
