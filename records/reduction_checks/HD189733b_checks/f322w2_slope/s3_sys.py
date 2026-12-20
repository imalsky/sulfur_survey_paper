"""Step 2b: orbit, ramp form and priors, start trim, y position and the spot crossing, one change at a time from
the least-squares baseline (MPS-ATLAS fixed, our orbit, multiplicative ramp, Fu D spot mask, 879-integration trim).

Sources of their choices:
- Zhang et al. 2025 Sec. 3: S = F (1 + A exp(-t/tau) + cy y + cx x + m (t - mean t)); a/R* 8.882 and b 0.6660 from
  the F322W2 white light, the average 8.884 and 0.66655 adopted; their transit times of the two filters differ by
  7.5 s and are averaged; spot crossing masked at phases -0.000519 to +0.00695. No start trim stated; Fu et al. 2024
  analysis C (their SPARTA reduction) trims the first 30 minutes.
- Fu et al. 2024 analysis A: inclination 85.714, a/R* 8.88; spot crossing fitted with a second-order polynomial of
  the white residuals, scaled per channel; analyses A, B phases -0.0005947 to +0.0068871; analysis D: first 100
  integrations dropped, integrations 6500-7200 masked, linear + exponential in time, quadratic in y.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, ORBIT, PER, R1_WHITE, Fitter, fit_all, lcfile, line, load  # noqa: E402

base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
wave, d0, e0 = base.wave.to_numpy(), base.d_lsq.to_numpy(), base.e_emcee.to_numpy()
dp, ep = base.d_pub.to_numpy(), base.e_pub.to_numpy()
T0 = ORBIT["t0"]


def orbit_ab(a, b, t0=T0):
    """Orbit dict from a/R* and impact parameter."""
    return {"t0": t0, "a": a, "inc": float(np.degrees(np.arccos(b / a)))}


ORB_Z_F322 = orbit_ab(8.882, 0.6660)
ORB_Z = orbit_ab(0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671))
ORB_FU = {"t0": T0, "a": 8.88, "inc": 85.714}
DT = 3.75 / 86400
WIN_Z = (T0 - 0.000519 * PER, T0 + 0.00695 * PER)
WIN_FU_AB = (T0 - 0.0005947 * PER, T0 + 0.0068871 * PER)
lc = load()
win_ours = (lc["t_all"][6500] - 1.0245 / 86400, lc["t_all"][7200] + 1.0245 / 86400)
print("ours b %.4f a %.4f inc %.4f" % (ORBIT["a"] * np.cos(np.radians(ORBIT["inc"])), ORBIT["a"], ORBIT["inc"]))
for k, o in (("Zhang F322W2", ORB_Z_F322), ("Zhang adopted", ORB_Z), ("Fu A", ORB_FU)):
    print("%-14s b %.4f a %.4f inc %.4f" % (k, o["a"] * np.cos(np.radians(o["inc"])), o["a"], o["inc"]))
for k, w in (("ours (Fu D)", win_ours), ("Zhang", WIN_Z), ("Fu A/B", WIN_FU_AB)):
    print(
        "spot window %-12s T0 %+.2f to %+.2f min (%.1f min)"
        % (k, (w[0] - T0) * 1440, (w[1] - T0) * 1440, (w[1] - w[0]) * 1440)
    )
res = {"wave": wave}


def run(name, data=None, **kw):
    """Refit every bin with one change from the baseline and log the slope change."""
    fitkw = kw.pop("fitkw", {})
    r = fit_all(data if data is not None else lc, fitkw=fitkw, **kw)
    d = r.depth.to_numpy()
    nb = (
        int(
            np.sum(
                np.isclose(r.r1, fitkw.get("r1_bounds", (5.0, 100.0))[0])
                | np.isclose(r.r1, fitkw.get("r1_bounds", (5.0, 100.0))[1])
            )
        )
        if "r1" in r
        else 0
    )
    print(
        line(name, wave, d, d0, e0, dp, ep, f"; r1 at bounds {nb}; median err {np.median(r.depth_err):.1f}"), flush=True
    )
    res[name] = d
    return r


print(line("baseline", wave, d0, d0, e0, dp, ep))
# orbit
run("orbit Zhang F322W2 white (8.882, 0.6660)", orbit=ORB_Z_F322)
run("orbit Zhang adopted (8.884, 0.66655)", orbit=ORB_Z)
run("orbit Fu A (8.88, 85.714)", orbit=ORB_FU)
run("t0 + 3.75 s", orbit={**ORBIT, "t0": T0 + DT})
run("t0 - 3.75 s", orbit={**ORBIT, "t0": T0 - DT})
# ramp form and priors
run("ramp off (linear only)", ramp=False)
run("r1 fixed at white 14.50/day", fitkw=dict(fix_r1=R1_WHITE))
run("r1 bounds 1-1000/day", fitkw=dict(r1_bounds=(1.0, 1000.0), r1_starts=(1, 3, 5, 10, 14.5, 30, 100, 300, 1000)))
run("additive form (Zhang eq. 1), no x, y", additive=True)
run(
    "additive form, r1 1-1000/day",
    additive=True,
    fitkw=dict(r1_bounds=(1.0, 1000.0), r1_starts=(1, 3, 5, 10, 14.5, 30, 100, 300, 1000)),
)
# start trim
for n in (0, 100, 300, 600, 1200, 1757):
    run(f"start trim {n} integrations ({n * 2.0488 / 60:.1f} min)", data=load(trim=n))
# position
run("+ y linear", ypos=lc["ypos"])
run("+ y quadratic (Fu D)", ypos=lc["ypos"], y2=True)
run("Fu D systematics: trim 100, y quadratic", data=(lc100 := load(trim=100)), ypos=lc100["ypos"], y2=True)
# spot crossing
run("spot mask Zhang phases", data=load(spot_int=None, spot_time=WIN_Z))
run("spot mask Fu A/B phases", data=load(spot_int=None, spot_time=WIN_FU_AB))
run("spot mask Zhang phases, t0 +3.75 s", data=load(spot_int=None, spot_time=(WIN_Z[0] + DT, WIN_Z[1] + DT)))
run(
    "spot mask widened to 30 min (3 min each side)",
    data=load(spot_int=None, spot_time=(win_ours[0] - 3 / 1440, win_ours[1] + 3 / 1440)),
)
lc_nomask = load(spot_int=None)
run("no spot mask, no spot model", data=lc_nomask)

# Fu A: white-light residuals in the window, fitted with a second-order polynomial, scaled per channel
d = xr.open_dataset(lcfile())
u_white = d["exotic-ld_quad_white"].values[0]
d.close()
wf = Fitter(lc_nomask["t"], lc_nomask["flux_white"], lc_nomask["err_white"], u_white)
inwin = (lc_nomask["t"] >= win_ours[0]) & (lc_nomask["t"] <= win_ours[1])
wmask = Fitter(lc["t"], lc["flux_white"], lc["err_white"], u_white)
vw = wmask.fit()
wf_model = Fitter(lc_nomask["t"], lc_nomask["flux_white"], lc_nomask["err_white"], u_white)
resid = wf_model.f / wf_model.model(vw) - 1
coef = np.polyfit(lc_nomask["t"][inwin] - T0, resid[inwin], 2)
tmpl = np.where(inwin, np.polyval(coef, lc_nomask["t"] - T0), 0.0)
print(
    "white spot bump: peak %.0f ppm, mean in window %.0f ppm, window rms of residual %.0f ppm"
    % (tmpl.max() * 1e6, resid[inwin].mean() * 1e6, resid[inwin].std() * 1e6)
)
r = run("no mask, Fu A spot template scaled per channel", data=lc_nomask, spot=tmpl)
print("spot scale per channel (1 = white):", np.round(r.ks.to_numpy(), 2).tolist())
pd.DataFrame(res).to_csv(f"{LOGS}/s3_sys.csv", index=False)
