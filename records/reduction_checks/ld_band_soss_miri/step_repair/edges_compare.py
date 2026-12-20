"""Compare two interval definitions on the MPS-ATLAS rows: midpoints (the G395 test) and edges anchored at 9000 A.

usage: edges_compare.py   (Eureka! Python -E -s; a 5500 K, log g 4.5, solar host)
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
P = HERE.parents[3]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(P / "code" / "reduction_pipeline"))
import ld_patch  # noqa: E402
import prefetch_ld  # noqa: E402
import reduce  # noqa: E402

LDD = P / "data" / "reduction_reference_files" / "exotic_ld_data"
w, mus, it = prefetch_ld.interpolated_model(str(LDD), reduce.LD_GRID, 0.0, 5500, 4.5)
print("rows", w.size, w[:3], w[-3:])
k = ld_patch.interval_edges(w, 9000.001)
m = np.concatenate([[1.5 * w[0] - 0.5 * w[1]], 0.5 * (w[:-1] + w[1:]), [1.5 * w[-1] - 0.5 * w[-2]]])
d = k - m
bad = np.where(np.abs(d) > 1e-3)[0]
print("edges differing by >1e-3 A:", bad.size)
for i in bad[:40]:
    print(f"  edge {i}: kurucz {k[i]:.4f} mid {m[i]:.4f}  rows {w[max(i - 1, 0)]:.3f} {w[min(i, w.size - 1)]:.3f}")
inside = np.all((k[:-1] < w) & (w < k[1:]))
print("kurucz edges bracket every row:", inside, " min width", np.diff(k).min())
bad2 = np.where(~((k[:-1] < w) & (w < k[1:])))[0]
print("rows not bracketed:", bad2[:10], w[bad2[:10]] if bad2.size else "")
sp = np.diff(w)
ch = np.where(np.abs(np.diff(sp)) > 1e-6)[0]
print("spacing changes after rows:", [(round(w[i + 1], 3), round(sp[i], 3), round(sp[i + 1], 3)) for i in ch][:20])
print("\n--- restricted to rows 5000 A to 130000 A")
sel = np.where((w > 5000) & (w < 130000))[0]
e = np.r_[sel, sel[-1] + 1]
d = (k - m)[e]
print("max |kurucz - mid| over edges:", np.abs(d).max())
for i in e[np.abs(d) > 1e-3]:
    print(
        f"  edge {i}: kurucz {k[i]:.4f} mid {m[i]:.4f}  rows {w[i - 1]:.3f} {w[i]:.3f}  widths k "
        f"{k[i] - k[i - 1]:.3f}/{k[i + 1] - k[i]:.3f} m {m[i] - m[i - 1]:.3f}/{m[i + 1] - m[i]:.3f}"
    )
print("bracketed in range:", np.all((k[sel] < w[sel]) & (w[sel] < k[sel + 1])))
print("\n--- bracketing range of the anchored edges (anchor 9000.0 exactly)")
k0 = ld_patch.interval_edges(w, 9000.0)
ok = (k0[:-1] < w) & (w < k0[1:])
j = int(np.searchsorted(w, 9000.0))
lo_ok = j
while lo_ok > 0 and ok[lo_ok - 1]:
    lo_ok -= 1
hi_ok = j
while hi_ok < w.size and ok[hi_ok]:
    hi_ok += 1
print(
    f"bracketed contiguously from row {lo_ok} ({w[lo_ok]:.3f} A, edge {k0[lo_ok]:.3f}) to row {hi_ok - 1} "
    f"({w[hi_ok - 1]:.3f} A, edge {k0[hi_ok]:.3f})"
)
print("max |edge(9000.0) - edge(9000.001)| in that range:", np.abs(k0 - k)[lo_ok : hi_ok + 1].max())
print("rows below:", np.round(w[lo_ok - 4 : lo_ok + 2], 3), "edges:", np.round(k0[lo_ok - 4 : lo_ok + 3], 3))
