"""Depth of the F444W dip at 2.12 um against the data on either side of it, with the same measure on every other 15 min window as the error."""
import numpy as np
z = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/unexplained_features/f444w_dip/hd209_sw_raw.npz"); hr = z["hr"]; out = {}
for n, r, ok in (("2.12 um", z["rs"], z["ok"]), ("F444W", z["rl"], z["long_ok"])):
    def amp(a, wid=.25, side=.3, gap=.05):
        k = ok & (hr > a - gap - side) & (hr < a + wid + gap + side); i = k & (hr >= a) & (hr < a + wid); s = k & ((hr < a - gap) | (hr >= a + wid + gap))
        if i.sum() < 200 or s.sum() < 400: return np.nan
        p = np.polyfit(hr[s], r[s], 1); return (r[i] - np.polyval(p, hr[i])).mean()
    a0 = np.arange(hr.min() + .4, hr.max() - .6, .25 / 3); v = np.array([amp(a) for a in a0]); far = (np.abs(a0 - .83) > .6) & np.isfinite(v) & (np.abs(np.abs(a0) - 1.5) > .25); out[n] = (amp(.83), v[far], a0[far])
    print(n, "dip %.0f ppm; same measure elsewhere: mean %.0f, scatter %.0f (%d windows), white-noise error %.0f" % (amp(.83), v[far].mean(), v[far].std(), far.sum(), r[ok].std() / np.sqrt(270) * 1.3))
a, b = out["2.12 um"], out["F444W"]; n = min(len(a[1]), len(b[1])); print("correlation of the two over other windows", np.corrcoef(a[1][:n], b[1][:n])[0, 1] if np.allclose(a[2][:n], b[2][:n]) else "n/a")
