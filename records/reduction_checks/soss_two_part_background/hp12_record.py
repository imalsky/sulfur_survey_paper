"""HAT-P-12b (Heinke et al. 2026 record, Zenodo 19356398): their own two-scale spectrum minus their standard one; least-squares box depths too."""
from pathlib import Path
import numpy as np
from astropy.io import fits
R = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction")
rd = lambda p: np.genfromtxt(p / "fit_lcurves/transspec.csv", delimiter=",")
a, b = rd(R), rd(R / "tweaks/background/differential")
print("columns", a.shape, a[0])
f = lambda p: fits.open(next((p / "pipeline_outputs_directory/Stage3").glob("*fullres.fits")))
A3, B3 = f(R), f(R / "tweaks/background/differential")
n = A3[3].data.shape[0]
it = np.r_[105:195]; oot = np.r_[1:95, n - 52:n]
for o, k, lab in ((1, 1, "order 1"), (2, 5, "order 2")):
    q = a[:, 4] == o if set(np.unique(a[:, 4])) <= {1., 2.} else np.ones(len(a), bool)
    d, e = (b[q, 2] - a[q, 2]) * 1e6, a[q, 3] * 1e6
    w = a[q, 0]
    print(lab, "their fits: two - one: weighted mean %+.1f ppm, rms %.1f, median error %.0f, max |d|/err %.2f" % (np.average(d, weights=e**-2), d.std(), np.median(e), np.abs(d / e).max()))
    wl = np.nanmedian(0.5 * (A3[k].data + A3[k + 1].data), 0)
    Fa, Fb = A3[k + 2].data, B3[k + 2].data
    fa, fb = np.nanmedian(Fa[oot], 0), np.nanmedian(Fb[oot], 0)
    ea = (0.63, 0.7, 0.75, 0.8, 0.85) if o == 2 else (0.85, 1.0, 1.3, 1.6, 1.9, 2.1, 2.4, 2.8)
    for lo, hi in zip(ea[:-1], ea[1:]):
        c = (wl > lo) & (wl < hi) & (fa > 0) & (fb > 0)
        dep = lambda F, g: np.nanmean(1 - np.nanmean(F[it], 0)[c] / np.nanmean(F[oot], 0)[c])
        la, lb = np.nansum(Fa[:, c], 1), np.nansum(Fb[:, c], 1)
        da, db = (1 - x[it].mean() / x[oot].mean() for x in (la, lb))
        s = (w > lo) & (w < hi)
        print("  %.2f-%.2f um: flux change %+.1fe-4, box depth change %+.2f ppm, their fitted %+.1f +- %.1f ppm" % (lo, hi, 1e4 * np.nanmedian((fb / fa - 1)[c]), 1e6 * (db - da), np.average(d[s], weights=e[s]**-2), d[s].std() / s.sum()**.5))
