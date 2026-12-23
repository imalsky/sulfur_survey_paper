"""Correlation of the figure's white residuals with ours at integration lags -3..+3, in chunks of 100 matched
integrations: a chunk whose peak sits at a lag other than 0 would mean their fluxes are misaligned with their times.
usage: lagcorr.py DET [LCDATA]"""
import sys
import numpy as np
DET = sys.argv[1]; C = sys.argv[2] if len(sys.argv) > 2 else None
sys.argv = ["x", DET, "1", "40"]
g = {}
exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/wl_compare.py").read().split("log = open")[0], g)
t, f = g["white"](C or g["fl"].lcfile(DET))
j, ok = g["match"](t)
keep = ok & np.isfinite(f[j])
T, A = g["tf"][keep], g["ff"][keep]
_, mA = g["fit"](T, A)
rA = A / mA - 1
_, mB = g["fit"](t[np.isfinite(f)], f[np.isfinite(f)])
rB_full = np.full(len(t), np.nan); rB_full[np.isfinite(f)] = f[np.isfinite(f)] / mB - 1
jj = j[keep]
lags = range(-3, 4)
print("chunk(start idx, t) " + " ".join(f"lag{l:+d}" for l in lags))
for s in range(0, len(T), 100):
    sl = slice(s, s + 100)
    cs = []
    for l in lags:
        k = jj[sl] + l
        v = (k >= 0) & (k < len(t))
        b = rB_full[k[v]]; a = rA[sl][v]; m = np.isfinite(b)
        cs.append(np.corrcoef(a[m], b[m])[0, 1])
    print(f"{s:4d} {T[sl].mean()-60632:.4f} " + " ".join(f"{c:+.2f}" for c in cs))
