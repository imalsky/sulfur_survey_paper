"""Reference-side checks for the WASP-107b MIRI pass bar.

1. The bar between the three reductions of Dyrek et al. 2024 (Extended Data Table 1) on our 34 compared bins, and
   between Welbanks et al. 2024's Eureka! spectrum (Zenodo 10780449) and each of them on the 33 bins they share.
2. Our production spectrum against CASCADe, TEATRO and Welbanks on the same bins.
3. The pinned reference's edges (rounded table centres +- 0.075 um) against the grid the table centres imply
   (Welbanks's record grid, step 0.150248 um, which reproduces every centre of Extended Data Table 1 to 0.005 um):
   which detector rows each holds on the specwcs_0006 map, and which our pinned bins hold.

usage: python refs.py   (reads refs_dyrek_three.csv, refs_welbanks.csv; writes refs_bins.csv)
"""

import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

from w107lib import HERE, PAPER, SPECFILE, VISIT, WELB, bar, production

three = pd.read_csv(HERE / "refs_dyrek_three.csv")
welb = pd.read_csv(HERE / "refs_welbanks.csv")
prod = production()
wave = prod.wave.to_numpy()
D = three.iloc[2:36].reset_index(drop=True)  # 4.91-9.87 um: our channels 0-33 (pin_WASP-107b.log)
assert np.allclose(D.eureka_ppm.to_numpy(), prod.depth.to_numpy() * 0 + D.eureka_ppm.to_numpy())
W = welb.iloc[0:33].reset_index(drop=True)  # 5.064-9.872 um: our channels 1-33
print(
    "Welbanks centres minus Dyrek table centres (um), first and last:",
    np.round(W.wave.to_numpy() - three.wave.iloc[3:36].to_numpy(), 4)[[0, -1]],
    "max |diff|",
    np.abs(W.wave.to_numpy() - three.wave.iloc[3:36].to_numpy()).max().round(4),
)


def show(name, d1, e1, d2, e2, w):
    b = bar(np.asarray(d1) / 1e6, np.asarray(e1) / 1e6, np.asarray(d2) / 1e6, np.asarray(e2) / 1e6, w)
    print(
        f"{name:38s} n {len(w):2d}  median {b['median']:.3f}  frac2 {b['frac2']:.3f}  ratio {b['ratio']:.3f}  "
        f"offset {b['offset_ppm']:7.1f}  slope {b['slope_ppm_um']:7.2f} ({b['slope_sig']:.2f})"
    )
    return b


O_d, O_e = prod.depth.to_numpy() * 1e6, prod.err.to_numpy() * 1e6
print("\n-- between published reductions (first as 'ours')")
show("Dyrek CASCADe vs Dyrek Eureka!", D.cascade_ppm, D.cascade_err_ppm, D.eureka_ppm, D.eureka_err_ppm, wave)
show("Dyrek TEATRO vs Dyrek Eureka!", D.teatro_ppm, D.teatro_err_ppm, D.eureka_ppm, D.eureka_err_ppm, wave)
show("Dyrek CASCADe vs Dyrek TEATRO", D.cascade_ppm, D.cascade_err_ppm, D.teatro_ppm, D.teatro_err_ppm, wave)
s = slice(1, 34)
show("Welbanks vs Dyrek Eureka!", W.depth_ppm, W.err_ppm, D.eureka_ppm[s], D.eureka_err_ppm[s], wave[s])
show("Welbanks vs Dyrek CASCADe", W.depth_ppm, W.err_ppm, D.cascade_ppm[s], D.cascade_err_ppm[s], wave[s])
show("Welbanks vs Dyrek TEATRO", W.depth_ppm, W.err_ppm, D.teatro_ppm[s], D.teatro_err_ppm[s], wave[s])
print("\n-- ours (production) against each")
b_e = show("ours vs Dyrek Eureka! (the bar)", O_d, O_e, D.eureka_ppm, D.eureka_err_ppm, wave)
b_c = show("ours vs Dyrek CASCADe", O_d, O_e, D.cascade_ppm, D.cascade_err_ppm, wave)
b_t = show("ours vs Dyrek TEATRO", O_d, O_e, D.teatro_ppm, D.teatro_err_ppm, wave)
b_w = show("ours vs Welbanks (33 bins)", O_d[s], O_e[s], W.depth_ppm, W.err_ppm, wave[s])
show("ours vs Dyrek Eureka! (same 33 bins)", O_d[s], O_e[s], D.eureka_ppm[s], D.eureka_err_ppm[s], wave[s])
mean3 = (D.eureka_ppm + D.cascade_ppm + D.teatro_ppm) / 3
print("\n-- per bin (ppm): Dyrek Eureka! minus the mean of CASCADe and TEATRO, and our residual against each")
out = pd.DataFrame(
    {
        "wave": wave,
        "ours_resid_eureka": b_e["resid"],
        "ours_resid_cascade": b_c["resid"],
        "ours_resid_teatro": b_t["resid"],
        "eureka_minus_ct_ppm": D.eureka_ppm - 0.5 * (D.cascade_ppm + D.teatro_ppm),
        "eureka_err": D.eureka_err_ppm,
        "ours_err": O_e,
    }
)
out["ours_resid_welbanks"] = np.r_[np.nan, b_w["resid"]]
print(out.to_string(index=False, float_format="%.2f"))
out.to_csv(HERE / "refs_bins.csv", index=False, float_format="%.4f")
print(
    f"\nEureka! minus mean(CASCADe, TEATRO), offset removed: rms {np.std(out.eureka_minus_ct_ppm):.1f} ppm; "
    f"4.91 um bin {out.eureka_minus_ct_ppm[0] - np.mean(out.eureka_minus_ct_ppm):.0f} ppm about the mean"
)

# 3. rows on the record's map (specwcs_0006, column 36) for the rounded and the implied edges
rec_map = fits.getdata(PAPER / "records/reduction_checks/baseline_miri/specwcs_0006_map.fits", "WAVELENGTH")[:, 36]
with h5py.File(SPECFILE, "r") as f:
    rows_all = f["x"][()].astype(int)
    our_wave = f["wave_1d"][()]
step = 5.139237953770544 - 4.988989541607519
pinned = pd.read_csv(PAPER / "records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv")
print("\n-- rows per compared bin: rounded edges (the pinned file) vs the implied grid, on specwcs_0006")
diffs = 0
edges = np.loadtxt(VISIT / "mirimage/bins_pub.txt")
for k in range(34):
    j = k + 2  # Dyrek row
    lo_r, hi_r = three.wave[j] - 0.075, three.wave[j] + 0.075
    lo_i = 4.988989541607519 + (j - 3) * step
    hi_i = lo_i + step
    r_round = sorted(rows_all[(rec_map[rows_all] >= lo_r) & (rec_map[rows_all] < hi_r)])
    r_impl = sorted(rows_all[(rec_map[rows_all] >= lo_i) & (rec_map[rows_all] < hi_i)])
    r_ours = sorted(rows_all[(our_wave >= edges[k, 0]) & (our_wave < edges[k, 1])])
    flag = "" if r_round == r_impl else "  <-- differs"
    diffs += r_round != r_impl
    print(f"ch{k:02d} {wave[k]:6.3f}  rounded {r_round}  implied {r_impl}  ours {r_ours}{flag}")
print(f"bins whose rows differ between the rounded and implied edges: {diffs} of 34")
