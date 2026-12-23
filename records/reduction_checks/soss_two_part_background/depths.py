"""R=100 depths of both arms and of the production Stage 3, one least-squares fit each at the production orbit and limb darkening.
usage: depths.py VISIT ORDER [--quick]. Bins, column masks, integration masks and coefficients are those of the production Stage 4 files."""
import json, sys
from pathlib import Path
import batman, h5py, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
A = Path(__file__).resolve().parent
v, o = sys.argv[1], int(sys.argv[2])
D = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions") / f"{v}_SOSS"
g = lambda s: next((D / f"order{o}/Stage4_sci").glob(f"*/ap0_bg0/*_{s}.h5"))
S, L = h5py.File(g("SpecData")), h5py.File(g("LCData"))
wv, x, bad = S["wave_1d"][:], S["x"][:].astype(int), S["optmask"][:].astype(bool)
lo, hi, u, tm = L["wave_low"][:], L["wave_hi"][:], L["exotic-ld_quad"][:], L["time"][:]
lcmask = L["mask"][:].astype(bool)
orb = json.loads((D / "orbit.json").read_text())["detectors"][f"order{o}"]
epf = next((D / f"order{o}/Stage5_white").glob("*/ap0_bg0/S5_fit_par.epf")).read_text()
per = float([l.split()[1] for l in epf.splitlines() if l.startswith("per ")][0])
k = {1: 3, 2: 7}[o]
rd = lambda p: fits.open(next(p.glob("*fullres.fits")))[k].data.astype(float)
F = {"production": rd(D / "exotedrf/secondpass/pipeline_outputs_directory/Stage3")}
for a in ("one", "two"):
    F[a] = rd(A / v / a / "pipeline_outputs_directory/Stage3")
same = np.array_equal(F["one"], F["production"], equal_nan=True)
r = F["one"] / F["production"] - 1
print(f"{v} order {o}: control Stage 3 flux bitwise equal to production: {same}; largest fractional difference {np.nanmax(np.abs(r)):.2e}")
colbad = bad.mean(0) > 0.5
tm = tm - np.floor(tm[0]) if tm[0] > 1e4 else tm
t0 = orb["t0_bmjd"]
full = L["time"][:]
if full[0] > 2.4e6: t0 = orb["t0_bjd_tdb"]
elif full[0] > 5e4: pass
else: t0 = t0 - orb["time_offset"]
pm = batman.TransitParams(); pm.t0, pm.per, pm.rp, pm.a, pm.inc, pm.ecc, pm.w, pm.limb_dark, pm.u = t0, per, orb["rp"], orb["a_rs"], orb["inc"], 0.0, 90.0, "quadratic", [0.2, 0.2]
model = batman.TransitModel(pm, full.copy(order="C"))
tc = full - full.mean()


def fit(y, uu, use):
    pm.u = list(uu)
    y = y / np.nanmedian(y)
    use = use & np.isfinite(y)
    def f(p, m):
        pm.rp = p[0]
        return (y[m] - model.light_curve(pm)[m] * (p[1] + p[2] * tc[m])) * 1e4
    p = np.array([orb["rp"], 1.008, 0.0])
    for _ in range(3):
        s = least_squares(f, p, args=(use,), x_scale=[1e-3, 1e-3, 1e-3]); p = s.x
        rr = np.full(y.size, np.inf); rr[use] = s.fun
        sd = s.fun.std(); new = use & (np.abs(rr) < 5 * sd)
        if new.sum() == use.sum(): break
        use = new
    C = np.linalg.inv(s.jac.T @ s.jac) * sd**2
    return p[0] ** 2, 2 * p[0] * C[0, 0] ** 0.5, use


rows = []
pub = pd.read_csv(D / f"spectrum/SOSS_ORDER{o}_R100.csv")
for i in range(len(lo)):
    c = (wv >= lo[i]) & (wv < hi[i]) & np.logical_not(colbad)
    if c.sum() < 2: continue
    use = np.logical_not(lcmask[i]) if lcmask.shape[1] == full.size else np.ones(full.size, bool)
    out = {"wl_lo": lo[i], "wl_hi": hi[i]}
    um = use
    for a in ("one", "two", "production"):
        d, e, um2 = fit(np.nansum(F[a][:, x[c]], 1), u[i], um)
        if a == "one": um = um2
        out[a], out[a + "_err"] = d * 1e6, e * 1e6
    m = np.nanmedian(F["one"][1:60][:, x[c]]); out["flux_ratio"] = np.nansum(np.nanmedian(F["two"][1:60][:, x[c]], 0)) / np.nansum(np.nanmedian(F["one"][1:60][:, x[c]], 0)) - 1
    j = np.argmin(np.abs(pub.wave - 0.5 * (lo[i] + hi[i])))
    out["installed"] = pub["rp/rs"][j] ** 2 * 1e6 if abs(pub.wave[j] - 0.5 * (lo[i] + hi[i])) < 1e-4 else np.nan
    out["installed_err"] = 2 * pub["rp/rs"][j] * 0.5e6 * (pub["rp/rs_err_low"][j] + pub["rp/rs_err_hih"][j])
    rows.append(out)
q = pd.DataFrame(rows); q["d"] = q.two - q.one
q.to_csv(A / f"{v}_order{o}_depths.csv", index=False)
z = (q.one - q.installed); print("control least squares - installed emcee: mean %+.1f ppm, rms %.1f, median installed error %.0f; median error ratio %.2f" % (z.mean(), z.std(), q.installed_err.median(), (q.one_err / q.installed_err).median()))
print("two - one: mean %+.2f ppm, rms about mean %.2f, largest |d|/err %.3f, slope %+.2f ppm/um" % (q.d.mean(), q.d.std(), (q.d.abs() / q.installed_err).max(), np.polyfit(0.5 * (q.wl_lo + q.wl_hi), q.d, 1)[0]))
for a, b in ((0.63, 0.75), (0.75, 0.85)) if o == 2 else ((0.85, 1.0), (1.0, 1.3), (1.3, 1.6), (1.6, 1.9), (1.9, 2.1), (2.1, 2.4), (2.4, 2.82)):
    s = (q.wl_lo >= a - 0.005) & (q.wl_hi <= b + 0.03)
    if s.any(): print(f"  {a}-{b} um: flux change {1e4*q.flux_ratio[s].mean():+.1f}e-4, depth change {q.d[s].mean():+.1f} ppm (rms {q.d[s].std():.1f}), bin error {q.installed_err[s].median():.0f}")
