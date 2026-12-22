"""HAT-P-1b NRS2: where the flat-fielded Stage 2 product is NaN. Per column: fraction of NaN pixels within +-3 rows of
the trace (trace row = peak of the noflat median image), in the first 50 integrations of segment 1, flat and noflat;
whether the NaN pattern is static in time; and the wavelength of the affected columns (noflat wavelength map).
usage: flatmap.py FLAT_CALINTS NOFLAT_CALINTS OUTCSV"""
import os
import sys

import numpy as np
from astropy.io import fits

fl, nf, out = sys.argv[1:4]
F = fits.open(fl)
N = fits.open(nf)
sF, sN = F["SCI"].data[:50].astype(float), N["SCI"].data[:50].astype(float)
wave = N["WAVELENGTH"].data if "WAVELENGTH" in N else None
med = np.nanmedian(sN, axis=0)
rows = np.nanargmax(np.nan_to_num(med, nan=-1e30), axis=0)
ncol = sF.shape[2]
fracF, fracN, static, wl = np.zeros(ncol), np.zeros(ncol), np.zeros(ncol, bool), np.full(ncol, np.nan)
for c in range(ncol):
    r0 = rows[c]
    rs = slice(max(r0 - 3, 0), r0 + 4)
    a = np.isnan(sF[:, rs, c])
    fracF[c] = a.mean()
    fracN[c] = np.isnan(sN[:, rs, c]).mean()
    static[c] = bool(np.all(a == a[0]))
    if wave is not None:
        wl[c] = np.nanmedian(wave[rs, c])
np.savetxt(out + ".tmp", np.column_stack([np.arange(ncol), rows, wl, fracF, fracN, static]), delimiter=",",
           header="col,trace_row,wave_um,nan_frac_flat,nan_frac_noflat,static_in_time")
os.replace(out + ".tmp", out)
ok = np.isfinite(wl)
print(f"aperture (+-3 rows) NaN fraction: flat {fracF.mean():.3f}, noflat {fracN.mean():.3f}; columns with any flat NaN "
      f"{(fracF > 0).sum()} of {ncol}; columns > 50% NaN {(fracF > 0.5).sum()}; pattern static in time in "
      f"{static.mean():.3f} of columns")
for lo, hi in ((3.8, 4.2), (4.2, 4.65), (4.65, 5.2)):
    sel = ok & (wl >= lo) & (wl < hi)
    print(f"  {lo}-{hi} um: flat NaN fraction {fracF[sel].mean():.3f} over {sel.sum()} columns")
