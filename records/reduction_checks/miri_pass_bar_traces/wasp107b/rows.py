"""Detector-row assignment: rebuild the 34 light curves from our Stage 4 SpecData rows, then move every bin by one
row either way (as if the reference's map sat one row off), and use the table centres' implied grid for the two
bins whose rows differ (ch32, ch33; refs.log). Least squares with the production model; each variant's change from
the rebuilt control is added to the production depths, errors scaled by the least-squares error ratio.

A rebuilt light curve sums optspec over the bin's rows (errors in quadrature) and is clipped at 5 sigma against a
20-integration running median, as Stage 4 clip_binned; the check against the Stage 4 file is printed.

usage: python rows.py   (writes rows.csv)
"""
import h5py
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

from w107lib import HERE, SPECFILE, bar, load, production, reference, run

with h5py.File(SPECFILE, "r") as f:
    rows = f["x"][()].astype(int)
    spec = f["optspec"][()]
    var = f["opterr"][()] ** 2
    bad = f["optmask"][()].astype(bool)
data = load()
prod = production()
ref = reference()
edges = np.loadtxt(HERE.parents[3] / "data/inhouse_reductions/WASP-107b_MIRI_LRS/mirimage/bins_pub.txt")
with h5py.File(SPECFILE, "r") as f:
    wave1d = f["wave_1d"][()]
base_rows = [rows[(wave1d >= lo) & (wave1d < hi)] for lo, hi in edges]


def build(row_sets):
    flux = np.zeros((len(row_sets), spec.shape[0]))
    err = np.zeros_like(flux)
    mask = np.zeros(flux.shape, bool)
    for k, rs in enumerate(row_sets):
        cols = np.flatnonzero(np.isin(rows, rs))
        s = np.where(bad[:, cols], np.nan, spec[:, cols])
        flux[k] = np.nansum(s, 1)
        err[k] = np.sqrt(np.nansum(np.where(bad[:, cols], np.nan, var[:, cols]), 1))
        mask[k] = np.all(bad[:, cols], 1)
        for _ in range(20):
            med = median_filter(np.where(mask[k], np.nan, flux[k]), size=20, mode="nearest")
            r = flux[k] - med
            sd = np.nanstd(np.where(mask[k], np.nan, r))
            new = mask[k] | (np.abs(r) > 5 * sd)
            if new.sum() == mask[k].sum():
                break
            mask[k] = new
    return flux, err, mask


variants = {"rebuilt": base_rows,
            "plus1": [rs + 1 for rs in base_rows],
            "minus1": [rs - 1 for rs in base_rows]}
implied = list(base_rows)
implied[32] = np.arange(253, 260)
implied[33] = np.arange(247, 253)
variants["implied_grid"] = implied
res = {}
for name, rs in variants.items():
    fl, er, mk = build(rs)
    if name == "rebuilt":
        rr = fl / data["flux"]
        print(f"rebuilt / Stage 4 flux: per-channel ratio spread (std/mean) max {np.nanmax(np.nanstd(rr, 1) / np.nanmean(rr, 1)):.2e}; "
              f"mask agreement {np.mean(mk == data['mask']):.4f}")
    res[name] = run(data, flux=fl, err=er, mask=mk)
c = res["rebuilt"]
out = pd.DataFrame({"wave": prod.wave})
rows_out = []
for name, r in res.items():
    d = prod.depth.to_numpy() + (r.depth - c.depth).to_numpy()
    e = prod.err.to_numpy() * (r.err / c.err).to_numpy()
    b = bar(d, e, ref.depth, ref.err, prod.wave)
    out[f"{name}_ddepth_ppm"] = (r.depth - c.depth).to_numpy() * 1e6
    out[f"{name}_resid"] = b["resid"]
    rows_out.append(f"{name:13s} median {b['median']:.3f} frac2 {b['frac2']:.3f} ratio {b['ratio']:.3f} offset "
                    f"{b['offset_ppm']:7.1f} slope {b['slope_ppm_um']:6.2f} ({b['slope_sig']:.2f})  "
                    f"rms change {np.std(out[f'{name}_ddepth_ppm']):.0f} ppm; ch0 resid {b['resid'][0]:.2f}, "
                    f"ch18 {b['resid'][18]:.2f}")
print("\n".join(rows_out))
out.to_csv(HERE / "rows.csv", index=False, float_format="%.3f")
