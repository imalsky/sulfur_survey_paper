"""Pass-bar references of the TEATRO HAT-P-12b MIRI LRS spectrum (NASA Exoplanet Archive spectra table 6155_2).

usage: python -I build_teatro_ref.py OUT_DIR

The table gives centres and depths only. Every TEATRO centre sits at a half-integer detector row of our Stage 3
wave_1d (the current CRDS map), with integer spacings, so TEATRO summed whole rows on that map: contiguous row
sets 2, 4, ..., 12 rows wide. Widths follow from n[i+1] = 2 (row[i] - row[i+1]) - n[i] with n[0] = 2 (the first
centre, row 391.5, is two rows below the window edge 393). Edges are our map's wavelengths at the row boundaries,
rounded as reduce.py writes them, and each bin is checked to hold exactly its rows (the check of
records/reduction_checks/baseline_miri/pin_reference_edges.py). Depth columns as the CASCADe reference
(make_pass_bar_reference.py): Rp/R* = sqrt(depth), error = depth error / (2 Rp/R*).

Writes:
  MIRI_LRS_TEATRO_rows.csv      TEATRO's own bins on our map (the exact reference; needs fits on these bins)
  MIRI_LRS_TEATRO_on_ours.csv   TEATRO rebinned onto the rows of our 25 production pub bins (a screen)
  MIRI_LRS_TEATRO_0006_on_ours.csv  the same screen if TEATRO's edges were midpoints of its centres on the
                                specwcs_0006 map (the CASCADe assumption)
  MIRI_LRS_CASCADe_vs_TEATRO.csv  CASCADe (pinned, unchanged) and TEATRO rebinned on the same rows
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

W = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
DEC = 6
out = Path(sys.argv[1])
rows_t = [
    ln.split()[:5]
    for ln in open(W / "records/published_spectra/raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_2.tbl")
    if ln.strip() and ln[0] not in "\\|"
]
cen = np.array([float(r[0]) for r in rows_t])
dep = np.array([float(r[2]) for r in rows_t]) / 100.0
derr = np.array([float(r[3]) for r in rows_t]) / 100.0
if not np.allclose(-np.array([float(r[4]) for r in rows_t]), derr * 100, rtol=0, atol=1e-12):
    sys.exit("asymmetric TEATRO errors")

spec = glob.glob(str(W / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/Stage3/*/*/*SpecData.h5"))[0]
with h5py.File(spec, "r") as f:
    x = np.asarray(f["x"][()], float)
    wo = np.asarray(f["wave_1d"][()], float)
o = np.argsort(x)
x, wo = x[o], wo[o]
xi = x.astype(int)


def wave_at(row):
    """Our map at a fractional row; linear extrapolation by half a row beyond the end rows."""
    row = np.asarray(row, float)
    v = np.interp(row, x, wo)
    v = np.where(row > x[-1], wo[-1] + (row - x[-1]) * (wo[-1] - wo[-2]), v)
    return np.where(row < x[0], wo[0] - (x[0] - row) * (wo[1] - wo[0]), v)


crow = np.interp(cen, wo[::-1], x[::-1])
if np.abs(crow - (np.floor(crow) + 0.5)).max() > 0.05:
    sys.exit(f"centres not at half-integer rows: {np.round(crow, 3)}")
crow = np.floor(crow) + 0.5
n = [2]
for i in range(len(crow) - 1):
    n.append(int(round(2 * (crow[i] - crow[i + 1]))) - n[-1])
n = np.array(n)
if (n <= 0).any() or (n % 2).any():
    sys.exit(f"widths not positive and even: {n}")
top = crow + n / 2  # larger row = shorter wavelength
bot = crow - n / 2
if not np.allclose(bot[:-1], top[1:]):
    sys.exit("bins do not touch")
lo, hi = np.round(wave_at(top), DEC), np.round(wave_at(bot), DEC)  # boundaries at half-integer rows
lines = []
for i in range(len(cen)):
    want = set(range(int(bot[i] + 0.5), int(top[i] + 0.5)))
    got = set(xi[(wo >= lo[i]) & (wo < hi[i])])
    if want != got:
        sys.exit(f"bin {i}: rows {sorted(want)} expected, edges hold {sorted(got)}")
    pix_mean = wo[np.isin(xi, list(want))].mean()
    lines.append(
        f"{cen[i]:8.4f} um: rows {min(want)}-{max(want)} ({n[i]:2d}), edges {lo[i]:.6f}-{hi[i]:.6f}, "
        f"centre row {crow[i]:.1f} -> {wave_at(crow[i]):.5f}, mean of pixel waves {pix_mean:.5f}, "
        f"published - row centre {1e3 * (cen[i] - wave_at(crow[i])):+.2f} nm"
    )
print("\n".join(lines))
rp = np.sqrt(dep)
t = pd.DataFrame(
    {
        "wave": 0.5 * (lo + hi),
        "wave_low": lo,
        "wave_hig": hi,
        "rp/rs": rp,
        "rp/rs_err_low": derr / (2 * rp),
        "rp/rs_err_hih": derr / (2 * rp),
        "row_first": bot + 0.5,
        "row_last": top - 0.5,
        "centre_published": cen,
    }
)
t.drop(columns=["row_first", "row_last", "centre_published"]).to_csv(
    out / "MIRI_LRS_TEATRO_rows.csv", float_format="%.10g"
)
t.to_csv(out / "MIRI_LRS_TEATRO_rows_annotated.csv", float_format="%.10g")
print(f"{len(t)} TEATRO bins hold whole rows of our map -> MIRI_LRS_TEATRO_rows.csv")


def rebin(target_lo, target_hi, row_of_bin, d, e, nrows):
    """Depth and error of each target bin from source bins, per detector row; inverse-variance per row."""
    dd, ee = [], []
    for a, b in zip(target_lo, target_hi):
        rs = xi[(wo >= a) & (wo < b)]
        j = row_of_bin(rs)
        if (j < 0).any():
            raise ValueError(f"rows of {a}-{b} outside the source bins")
        w = 1.0 / (nrows[j] * e[j] ** 2)  # one row of source bin j carries 1/(n_j e_j^2)
        dd.append(np.sum(w * d[j]) / np.sum(w))
        ee.append(1.0 / np.sqrt(np.sum(w)))
    return np.array(dd), np.array(ee)


def teatro_row_bin(rs):
    j = np.full(len(rs), -1)
    for i in range(len(cen)):
        j[(rs >= bot[i] + 0.5) & (rs <= top[i] - 0.5)] = i
    return j


ours = np.atleast_2d(np.loadtxt(W / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/bins_pub.txt"))
d_r, e_r = rebin(ours[:, 0], ours[:, 1], teatro_row_bin, dep, derr, n.astype(float))
rp_r = np.sqrt(d_r)
pd.DataFrame(
    {
        "wave": ours.mean(1),
        "wave_low": ours[:, 0],
        "wave_hig": ours[:, 1],
        "rp/rs": rp_r,
        "rp/rs_err_low": e_r / (2 * rp_r),
        "rp/rs_err_hih": e_r / (2 * rp_r),
    }
).to_csv(out / "MIRI_LRS_TEATRO_on_ours.csv", float_format="%.10g")

# Alternative: TEATRO edges taken as midpoints of its centres on the specwcs_0006 map (column 36), as CASCADe was.
m6 = np.asarray(
    fits.getdata(W / "records/reduction_checks/baseline_miri/specwcs_0006_map.fits", "WAVELENGTH")[:, 36], float
)
e_mid = np.concatenate(
    [[cen[0] - (cen[1] - cen[0]) / 2], 0.5 * (cen[1:] + cen[:-1]), [cen[-1] + (cen[-1] - cen[-2]) / 2]]
)
rec_wave = m6[xi]  # 0006 wavelength of each of our rows


def teatro0006_bin(rs):
    w6 = m6[rs]
    j = np.searchsorted(e_mid, w6, side="right") - 1
    j[(j < 0) | (j >= len(cen))] = -1
    return j


n6 = np.array([np.sum((rec_wave >= e_mid[i]) & (rec_wave < e_mid[i + 1])) for i in range(len(cen))], float)
d_6, e_6 = rebin(ours[:, 0], ours[:, 1], teatro0006_bin, dep, derr, n6)
rp_6 = np.sqrt(d_6)
pd.DataFrame(
    {
        "wave": ours.mean(1),
        "wave_low": ours[:, 0],
        "wave_hig": ours[:, 1],
        "rp/rs": rp_6,
        "rp/rs_err_low": e_6 / (2 * rp_6),
        "rp/rs_err_hih": e_6 / (2 * rp_6),
    }
).to_csv(out / "MIRI_LRS_TEATRO_0006_on_ours.csv", float_format="%.10g")

cas = pd.read_csv(W / "records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke_pinned.csv", index_col=0)
cas = cas[(cas.wave_low >= ours[0, 0] - 1e-6) & (cas.wave_hig <= ours[-1, 1] + 1e-6)].reset_index(drop=True)
pd.DataFrame(
    {
        "wave": cas.wave,
        "wave_low": cas.wave_low,
        "wave_hig": cas.wave_hig,
        "d_cascade": cas["rp/rs"] ** 2,
        "e_cascade": 2 * cas["rp/rs"] * cas["rp/rs_err_low"],
        "d_teatro": d_r,
        "e_teatro": e_r,
        "d_teatro0006": d_6,
        "e_teatro0006": e_6,
    }
).to_csv(out / "MIRI_LRS_CASCADe_vs_TEATRO.csv", float_format="%.10g")
print("rebinned TEATRO onto our 25 pub bins (rows): MIRI_LRS_TEATRO_on_ours.csv, MIRI_LRS_TEATRO_0006_on_ours.csv")
