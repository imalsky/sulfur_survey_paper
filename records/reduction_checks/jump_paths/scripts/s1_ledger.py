"""Stage 1 pixel ledger: sigma-clip (sc) against two-point (tp) jump paths on the 120-integration stand-in.

usage: s1_ledger.py RUNS_DIR INPUT     (INPUT: orig or inj3000; uses runs/<INPUT>_{sc,tp,nj,tp10} when present)

For each method: JUMP flags per group and region; NaN pixels in the aperture; the aperture nansum per integration.
Then sc against tp: the nansum difference split into pixels finite in both and finite in one, the pixels that
cause it (row, column, DQ, both group differences, rates), and for pixels flagged by one method only, how far
the flagged group difference sits from the same pixel's differences in the other integrations (robust z).
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits

runs, inp = pathlib.Path(sys.argv[1]), sys.argv[2]
AP_ROWS, COL0 = slice(11, 19), 766
REGIONS = {"trace 11-18": np.r_[11:19], "wings 7-10,19-22": np.r_[7:11, 19:23], "bkg 0-5,26-31": np.r_[0:6, 26:32]}
JUMP, DNU, SAT = 4, 1, 2


def load(method: str):
    """Return rate, DQ, GROUPDQ and ramp arrays of one method, or None without rateints output."""
    d = runs / f"{inp}_{method}" / "s1"
    s1 = sorted(d.glob("S1_*"))[0]
    ri = sorted(s1.glob("*rateints.fits"))
    if not ri:
        return None
    sci, dq = fits.getdata(ri[0], "SCI"), fits.getdata(ri[0], "DQ")
    jf = sorted(s1.glob("*_jump.fits"))
    gdq = ramp = None
    if jf:
        gdq = fits.getdata(jf[0], "GROUPDQ")
        ramp = fits.getdata(jf[0], "SCI")
    return {"sci": sci, "dq": dq, "gdq": gdq, "ramp": ramp}


M = {m: load(m) for m in ("sc", "tp", "nj", "tp10") if (runs / f"{inp}_{m}" / "s1").exists()}
M = {k: v for k, v in M.items() if v is not None}
print(f"input {inp}; methods with Stage 1 output: {list(M)}")
for m, v in M.items():
    ap = v["sci"][:, AP_ROWS, COL0:]
    line = (
        f"[{m}] aperture nansum median {np.median(np.nansum(ap, axis=(1, 2))):.6g} DN/s;"
        f" NaN aperture pixels per int {np.isnan(ap).sum() / ap.shape[0]:.1f}"
    )
    if v["gdq"] is not None:
        g = v["gdq"]
        parts = []
        for name, rows in REGIONS.items():
            sub = g[:, :, rows, COL0:]
            parts.append(
                f"{name}: g2 {((sub[:, 1] & JUMP) > 0).mean():.2e}, g3 {((sub[:, 2] & JUMP) > 0).mean():.2e}"
            )
        line += (
            f"\n      JUMP flags (fraction of pixel-integrations; total {int(((g & JUMP) > 0).sum())}): "
            + "; ".join(parts)
        )
        line += (
            f"\n      groups with SAT in aperture: g1 {((g[:, 0, AP_ROWS, COL0:] & SAT) > 0).sum()},"
            f" g2 {((g[:, 1, AP_ROWS, COL0:] & SAT) > 0).sum()}, g3 {((g[:, 2, AP_ROWS, COL0:] & SAT) > 0).sum()}"
        )
    print(line)

if "sc" not in M or "tp" not in M:
    sys.exit(0)
a, b = M["sc"], M["tp"]
A, B = a["sci"][:, AP_ROWS, COL0:], b["sci"][:, AP_ROWS, COL0:]
fa, fb = np.isfinite(A), np.isfinite(B)
both = fa & fb
sum_a, sum_b = np.nansum(A, axis=(1, 2)), np.nansum(B, axis=(1, 2))
common = np.where(both, A - B, 0).sum(axis=(1, 2))
only_b = np.where(fb & ~fa, B, 0).sum(axis=(1, 2))
only_a = np.where(fa & ~fb, A, 0).sum(axis=(1, 2))
rel = (sum_a / sum_b - 1) * 100
print(
    f"\nsc vs tp, aperture nansum: sc/tp-1 median {np.median(rel):+.3f} %,"
    f" range {rel.min():+.3f} to {rel.max():+.3f} %"
)
print(
    f"  split per int, % of tp sum (median, min, max): common pixels {np.median(common / sum_b * 100):+.4f} "
    f"({(common / sum_b * 100).min():+.4f}, {(common / sum_b * 100).max():+.4f}); "
    f"finite only in tp {-np.median(only_b / sum_b * 100):+.4f}; "
    f"finite only in sc {np.median(only_a / sum_b * 100):+.4f}"
)
print(
    f"  pixels finite only in tp per int: {(fb & ~fa).sum(axis=(1, 2)).min()}-{(fb & ~fa).sum(axis=(1, 2)).max()};"
    f" finite only in sc: {(fa & ~fb).sum(axis=(1, 2)).min()}-{(fa & ~fb).sum(axis=(1, 2)).max()}"
)
nanmask_a = ~fa
stat = nanmask_a.all(axis=0)
print(
    f"  pixels NaN in sc in every integration: {stat.sum()};"
    f" NaN in tp in every integration: {(~fb).all(axis=0).sum()}"
)
r, c = np.nonzero((~fa & fb).any(axis=0))
print(f"  pixels NaN in sc but finite in tp, in some integration: {r.size}")
for rr, cc in list(zip(r, c))[:15]:
    col = cc + COL0
    row = rr + AP_ROWS.start
    n = int((~fa[:, rr, cc] & fb[:, rr, cc]).sum())
    print(
        f"    row {row} col {col}: NaN in sc in {n} ints; tp rate median {np.nanmedian(B[:, rr, cc]):.1f}; "
        f"sc DQ {np.bitwise_or.reduce(a['dq'][:, row, col])} tp DQ {np.bitwise_or.reduce(b['dq'][:, row, col])}; "
        f"rate share of aperture {np.nanmedian(B[:, rr, cc]) / np.median(sum_b) * 100:.3f} %"
    )
big = np.argsort(np.abs(common / sum_b))[::-1][:10]
print("  integrations with the largest common-pixel difference (int: % of tp sum, pixels differing):")
for i in big:
    nd = int((np.abs(np.where(both[i], A[i] - B[i], 0)) > 0).sum())
    print(f"    {i}: {common[i] / sum_b[i] * 100:+.4f} %, {nd} pixels")

# Flags present in one method only, aperture and background: where, and the robust z of the flagged difference.
ga, gb = a["gdq"], b["gdq"]
ramp = b["ramp"]
diffs = np.diff(ramp.astype(np.float64), axis=1)  # (int, 2, row, col)
med = np.nanmedian(diffs, axis=0)
mad = 1.4826 * np.nanmedian(np.abs(diffs - med), axis=0)
z = (diffs - med) / mad
for name, rows in REGIONS.items():
    ja = (ga[:, 1:, rows, COL0:] & JUMP) > 0
    jb = (gb[:, 1:, rows, COL0:] & JUMP) > 0
    zz = z[:, :, rows, COL0:]
    ob, oa, bo = jb & ~ja, ja & ~jb, ja & jb
    q = lambda s: np.percentile(np.abs(zz[s]), [10, 50, 90]) if s.any() else [np.nan] * 3
    print(
        f"  {name}: flagged by both {bo.sum()}, tp only {ob.sum()}, sc only {oa.sum()}; |robust z| of the flagged "
        f"difference (10/50/90 %): both {np.round(q(bo), 1)}, tp only {np.round(q(ob), 1)},"
        f" sc only {np.round(q(oa), 1)}"
    )
    # Unflagged hits: |z| > 10 under each method without a flag
    hit = np.abs(zz) > 10
    print(
        f"      differences with |z| > 10: {hit.sum()}; unflagged by sc {(hit & ~ja).sum()},"
        f" unflagged by tp {(hit & ~jb).sum()}"
    )
# Sign of the flagged differences on the trace under tp only, and which difference (d1 or d2)
rows = REGIONS["trace 11-18"]
ja = (ga[:, 1:, rows, COL0:] & JUMP) > 0
jb = (gb[:, 1:, rows, COL0:] & JUMP) > 0
ob = jb & ~ja
zz = z[:, :, rows, COL0:]
print(
    f"  trace, tp-only flags: in d1 {ob[:, 0].sum()}, in d2 {ob[:, 1].sum()}; z>0 {(zz[ob] > 0).sum()},"
    f" z<0 {(zz[ob] < 0).sum()};"
    f" both differences flagged in one ramp {(ob[:, 0] & ob[:, 1]).sum()}"
)
bright = np.nanmedian(B[:, :, :], axis=0)
# flag rate against brightness on the trace
edges = np.nanpercentile(bright, [0, 50, 90, 99, 100])
for lo, hi in zip(edges[:-1], edges[1:]):
    sel = (bright >= lo) & (bright <= hi)
    print(
        f"  trace pixels with rate {lo:.0f}-{hi:.0f} DN/s: tp flag rate {jb.any(axis=1)[:, sel].mean():.2e}, "
        f"sc flag rate {ja.any(axis=1)[:, sel].mean():.2e}"
    )
# Rates of pixel-integrations flagged by tp only, against sc and nj
if "nj" in M:
    N = M["nj"]["sci"][:, AP_ROWS, COL0:]
    sel = ob.any(axis=1) & both & np.isfinite(N)
    print(
        f"  trace pixel-ints flagged by tp only ({sel.sum()}): median rate tp/nj-1"
        f" {np.median(B[sel] / N[sel] - 1) * 100:+.3f} %,"
        f" sc/nj-1 {np.median(A[sel] / N[sel] - 1) * 100:+.3f} %; summed (tp-sc) over them per int "
        f"{np.sum(np.where(sel, B - A, 0)) / A.shape[0] / np.median(sum_b) * 1e6:+.1f} ppm of the aperture"
    )
    sel2 = ~ob.any(axis=1) & both & np.isfinite(N)
    print(
        f"  other trace pixel-ints: median tp/nj-1 {np.median(B[sel2] / N[sel2] - 1) * 100:+.4f} %, sc/nj-1 "
        f"{np.median(A[sel2] / N[sel2] - 1) * 100:+.4f} %"
    )
    sum_n = np.nansum(N, axis=(1, 2))
    print(
        f"  aperture nansum: sc/nj-1 median {np.median(sum_a / sum_n - 1) * 100:+.3f} %,"
        f" tp/nj-1 {np.median(sum_b / sum_n - 1) * 100:+.3f} %;"
        f" NaN per int nj {np.isnan(N).sum() / N.shape[0]:.1f}"
    )
