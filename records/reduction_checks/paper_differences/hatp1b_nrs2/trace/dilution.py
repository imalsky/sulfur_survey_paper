"""Published (Eureka! column) minus ours against 1/stellar flux per bin: an unremoved additive background b dilutes the
depth by depth * b / F, so it rises with 1/F. Regression, circular-shift p. Also the sky level per bin (skylev)."""
import os, sys
import numpy as np, pandas as pd, xarray as xr
H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2"
b = pd.read_csv(f"{H}/trace/bins.csv")
d = xr.open_dataset("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/nrs2/Stage4_pub/S4_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S4_hatp1b_nrs2_ap4_bg8_LCData.h5")
F = np.nanmedian(np.where(d.mask.values, np.nan, d.data.values)[:, :400], axis=1)
sky = np.nanmedian(d.skylev.values[:, :400], axis=1)
w = d.wavelength.values
assert np.allclose(w, b.wave, atol=1e-4)
r = b.resid.to_numpy()
ok = np.isfinite(r)
lines = []
for name, x in (("1/F", 1 / F), ("sky/F", sky / F)):
    xs = (x - x[ok].mean()) / x[ok].std()
    c = np.corrcoef(xs[ok], r[ok])[0, 1]
    A = np.column_stack([x[ok], np.ones(ok.sum())])
    co, *_ = np.linalg.lstsq(A, r[ok], rcond=None)
    null = np.array([np.corrcoef(np.roll(xs[ok], k), r[ok])[0, 1] for k in range(3, ok.sum() - 3)])
    lines.append(f"resid vs {name}: corr {c:+.3f}, circular-shift p {np.mean(np.abs(null) >= abs(c)):.3f}; range of {name} {x.min():.3g}-{x.max():.3g}; "
                 f"fitted coefficient implies {co[0] * (x.max() - x.min()):+.1f} ppm across the range")
up = w > 4.65
lines.append(f"F ratio red/blue of 4.65 um: {F[up].mean() / F[np.logical_not(up)].mean():.3f}; sky/F ratio {np.mean(sky[up] / F[up]) / np.mean(sky[np.logical_not(up)] / F[np.logical_not(up)]):.3f}")
lines.append(f"dilution needed for -51 ppm at depth {np.mean(b.resid) if False else 13870:.0f} ppm: b/F = {51 / 13870:.4f}")
print("\n".join(lines))
open(f"{H}/trace/dilution.log", "w").write("\n".join(lines) + "\n")
# model comparison on the residual: constant + {line in wavelength, step at 4.65, 1/F, sky/F}
x0 = w[ok]
rr = r[ok]
models = {"line": x0 - x0.mean(), "step4.65": (x0 > 4.65).astype(float), "1/F": 1 / F[ok], "sky/F": sky[ok] / F[ok]}
out = []
for k, v in models.items():
    A = np.column_stack([v, np.ones(len(v))])
    co, *_ = np.linalg.lstsq(A, rr, rcond=None)
    res = rr - A @ co
    out.append(f"{k}: rms {res.std():.1f} ppm, R2 {1 - res.var() / rr.var():.3f}")
for pair in (("line", "1/F"), ("step4.65", "1/F")):
    A = np.column_stack([models[pair[0]], models[pair[1]], np.ones(len(rr))])
    co, *_ = np.linalg.lstsq(A, rr, rcond=None)
    res = rr - A @ co
    out.append(f"{pair[0]} + {pair[1]}: rms {res.std():.1f}, R2 {1 - res.var() / rr.var():.3f}")
print("models:", "; ".join(out))
open(f"{H}/trace/dilution.log", "a").write("models: " + "; ".join(out) + "\n")
