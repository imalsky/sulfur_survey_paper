"""HD 209458b F444W: is the dip at +0.83 to +1.08 h in the public light curves of a second Eureka! reduction (Zenodo 22896242)?"""
import json, sys
from pathlib import Path
import h5py, numpy as np
P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
F = P / "records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload/light curves/HD209_f444w_Eureka_spectroscopic_light_curves.h5"
h = h5py.File(F); h.visititems(lambda n, o: print(n, o.shape, o.dtype) if hasattr(o, "shape") else None)
src = open(Path(__file__).with_name("dip.py")).read().split('d = read("sci"); t')[0]
exec(src)
t = np.asarray(h["time"][:], float); f = np.asarray(h["data"][:], float); e = np.asarray(h["err"][:], float)
if f.shape[0] == t.size: f, e = f.T, e.T
print("time", t[0], t[-1], t.size, "t0", t0)
if t[0] > 2.4e6: t = t - 2400000.5
u = read("sci")["exotic-ld_quad_white"][0]
m = np.asarray(h["nan_mask"][:], bool)
f = np.where(m, np.nan, f) if m.mean() < 0.5 else np.where(m, f, np.nan)
lvl = np.nanmedian(f, 1)[:, None]; n = f / lvl
med = np.nanmedian(n, 0); d = n - med; bad = np.abs(d) > 6 * 1.48 * np.nanmedian(np.abs(d), 1)[:, None]; print("points cut", bad.sum(), "of", bad.size)
wf = np.nansum(np.where(bad, med, n) * lvl, 0) / lvl.sum(); wf[np.abs(np.r_[0, np.diff(wf)]) > 0.004] = np.nan; we = np.full(t.size, np.nanstd(np.diff(wf)) / 2**.5)
good = np.isfinite(wf); hr = (t - t0) * 24
r, p = residual(t, np.where(good, wf, 1), we, u, good)
win = good & (hr > 0.83) & (hr < 1.08); print("their white curve: rp %.5f, rms %.0f ppm, in the window %+.0f +- %.0f ppm" % (p[0], r[good].std(), r[win].mean(), r[good].std() / win.sum()**.5))
print(" ".join(f"{a+1/24:+.2f}:{r[good & (hr >= a) & (hr < a + 1/12)].mean():+.0f}" for a in np.arange(0.5, 1.5, 1/12)))
