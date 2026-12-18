"""Are the reconstructed record series linear combinations of our trace series (centroid_y, centroid_sy,
centroid_x, centroid_sx), at some lag? R^2 of the high-passed parts (the slow part is degenerate with the
polynomial and ramp) and of the full series, for lags -15..15 integrations.
"""

import glob, h5py, numpy as np
from scipy.ndimage import median_filter
import lcfit as L

tr, *_ = L.record(nchan=1)
t, d, e, k, ld_o, ex = L.ours()
f = glob.glob(L.S4 + "*LCData.h5")[0]
with h5py.File(f) as h:
    cs = {n: h[n][()] for n in ("centroid_y", "centroid_sy", "centroid_x", "centroid_sx")}
idx = np.abs(tr[:, None] - t[None, :]).argmin(axis=1)
for tag in ("", "_fixpub"):
    R = np.load(f"recovered_regs{tag}.npy")
    for j in range(2):
        s = R[j]
        best = []
        for lag in range(-15, 16):
            ii = np.clip(idx + lag, 0, t.size - 1)
            X = np.column_stack([np.ones(tr.size)] + [cs[n][ii] for n in cs])
            out = []
            for hp in (True, False):
                y = s - median_filter(s, 31) if hp else s
                XX = X - median_filter(X, size=(31, 1)) if hp else X
                if hp:
                    XX[:, 0] = 1.0
                c, *_ = np.linalg.lstsq(XX[20:-20], y[20:-20], rcond=None)
                r = y[20:-20] - XX[20:-20] @ c
                out.append(1 - np.var(r) / np.var(y[20:-20]))
            best.append((lag, *out))
        best = np.array(best)
        i0 = int(np.argmax(best[:, 1]))
        print(
            f"series {j + 1}{tag or ' (rp free)'}: R2 high-pass at lag 0 {best[15, 1]:.3f}, "
            f"best {best[i0, 1]:.3f} at lag {int(best[i0, 0])}; "
            f"R2 full at lag 0 {best[15, 2]:.3f}, best {best[:, 2].max():.3f}"
        )
