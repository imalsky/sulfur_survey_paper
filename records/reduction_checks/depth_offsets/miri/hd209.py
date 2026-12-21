"""HD 209458b MIRI: rung 1 reproduces production; then Chubb et al. 2026 orbit (t0, a/R*), their limb darkening, both."""
import numpy as np
import pandas as pd
import xarray as xr

from lsqlib import OUT, PAPER, load, offset_change, run

T = "HD209458b_MIRI_LRS"
RAW = PAPER + "/data/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant/"
# Chubb et al. 2026 Sec. 3 (records/planet_papers/pdf/chubb.txt lines 762-766): i 86.71, a/R* 8.78, t0 2460140.48408
THEIRS = dict(t0=2460140.48408 - 2400000.5, a=8.78, inc=86.71)

L = load(T)
base = pd.read_csv(OUT / f"base_{T}.csv")
assert np.allclose(base.wave, L["wave"], atol=2e-3), (base.wave.values, L["wave"])
nc = xr.open_dataset(RAW + "transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc")
n = len(L["wave"])
ld_th = np.stack([nc.limb_darkening_coeff_u1.values[:n], nc.limb_darkening_coeff_u2.values[:n]], 1)
print("orbit ours", L["orb"], "theirs", THEIRS, "dt0 s", (THEIRS["t0"] - L["orb"]["t0"]) * 86400)
print("LD ours (first 3)", L["ld"][:3].round(4).tolist(), "theirs", ld_th[:3].round(4).tolist())

V = {
    "control": {},
    "t0": dict(orb=dict(t0=THEIRS["t0"])),
    "a": dict(orb=dict(a=THEIRS["a"])),
    "orbit": dict(orb=THEIRS),
    "ld": dict(ld=ld_th),
    "orbit_ld": dict(orb=THEIRS, ld=ld_th),
}
res = {k: run(L, **kw) for k, kw in V.items()}
c = res["control"]
dd = (c.depth - base.d_ours) * 1e6
print(f"rung1 control minus production: mean {dd.mean():.2f} rms {dd.std():.2f} max {abs(dd).max():.2f} ppm; "
      f"err ratio median {np.median(c.err / base.e_ours):.3f}")
rows = []
bins = pd.DataFrame(dict(wave=base.wave, prod=base.d_ours * 1e6, pub=base.d_pub * 1e6))
for k, r in res.items():
    bins[k] = r.depth * 1e6
    o = offset_change(base, r.depth, c.depth)
    rows.append(dict(variant=k, **{x: round(y, 1) for x, y in o.items()}))
out = pd.DataFrame(rows)
print(out.to_string(index=False))
out.to_csv(OUT / "hd209_variants.csv", index=False)
bins.to_csv(OUT / "hd209_variants_bins.csv", index=False)
