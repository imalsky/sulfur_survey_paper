"""HAT-P-12b MIRI vs CASCADe: rung 1 (free ramp, and ramp held at the emcee medians), then the only CASCADe values on
disk (Crouzet et al. 2025 NIRSpec CASCADe a/R* 11.72, i 88.9) and the start-of-visit treatments as sensitivities."""
import numpy as np
import pandas as pd

from lsqlib import OUT, load, offset_change, run

T = "HAT-P-12b_MIRI_LRS"
L = load(T)
base = pd.read_csv(OUT / f"base_{T}.csv")
assert np.allclose(base.wave, L["wave"], atol=2e-3)
print("orbit", L["orb"], "clip", L["clip"], "ramp", L["ramp"])
V = {
    "free_ramp": dict(ramp="free"),
    "fixed_ramp": dict(ramp="fixed"),
    "cascade_nirspec_orbit": dict(ramp="fixed", orb=dict(a=11.72, inc=88.9)),
    "noramp_trim6": dict(ramp="none"),
    "noramp_trim100": dict(ramp="none", cut=100),
    "noramp_trim200": dict(ramp="none", cut=200),
    "noramp_trim300": dict(ramp="none", cut=300),
    "ramp_trim50": dict(ramp="free", cut=50),
}
res = {k: run(L, **kw) for k, kw in V.items()}
for k in ("free_ramp", "fixed_ramp"):
    dd = (res[k].depth - base.d_ours) * 1e6
    print(f"rung1 {k} minus production: mean {dd.mean():.2f} rms {dd.std():.2f} max {abs(dd).max():.2f}; "
          f"weighted offset change {offset_change(base, res[k].depth, base.d_ours)['change']:.1f}")
ctrl = res["fixed_ramp"].depth
rows = []
bins = pd.DataFrame(dict(wave=base.wave, prod=base.d_ours * 1e6, pub=base.d_pub * 1e6))
for k, r in res.items():
    bins[k] = r.depth * 1e6
    rows.append(dict(variant=k, **{x: round(y, 1) for x, y in offset_change(base, r.depth, ctrl).items()}))
out = pd.DataFrame(rows)
print("deltas against the fixed-ramp control:")
print(out.to_string(index=False))
out.to_csv(OUT / "h12_variants.csv", index=False)
bins.to_csv(OUT / "h12_variants_bins.csv", index=False)
