"""Zeroth orders under the order-1 trace, found in the deep frame alone: the spatial profile of 12 columns minus the mean profile of the 12-30 columns on
either side. A stellar line scales the whole profile and cancels; a zeroth order adds light at one place, so the positive part of the difference is the
share of the box flux it adds. Shares above 5 robust scatters of the visit are listed; depth change = share x depth.
The search of soss_field_stars/zero.py, which starts at 1.0 um, taken down to 0.86 um."""
import sys; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
import warnings; warnings.simplefilter("ignore")
U = np.arange(-17, 18); MASK = {"WASP-39b": [(1.2547, 1.2565), (1.9965, 2.0209), (2.2384, 2.2403), (2.2975, 2.3121), (2.4315, 2.4334), (2.4839, 2.4847), (2.4947, 2.5095), (2.5343, 2.5540), (2.7054, 2.7073), (2.8007, 2.8027)], "WASP-96b": [(2.0437, 2.0584)], "WASP-107b": [(.935, .945), (1.098, 1.112), (1.775, 1.785), (1.834, 1.844)]}
R = {}
for v in HOST:
    fr = Frame(v); P = np.full((2048, U.size), np.nan)
    for k in range(6, 2042):
        c = fr.cen[1][k]
        if np.isfinite(c): p = np.interp(U + c, np.arange(fr.d.shape[0]), fr.d[:, k], left=np.nan, right=np.nan); P[k] = p / np.nansum(p)
    S = np.full(2048, np.nan); at = np.zeros(2048)
    for k in range(40, 2008):
        m = np.nanmedian(P[k - 6:k + 6], 0); s = .5 * (np.nanmedian(P[k - 30:k - 12], 0) + np.nanmedian(P[k + 12:k + 30], 0)); d = gaussian_filter1d(m - s, 1.5); S[k] = np.clip(d, 0, None).sum(); at[k] = U[np.nanargmax(d)] if np.isfinite(d).any() else np.nan
    R[v] = (fr.wl1, S, at)
common = np.nanmedian([R[v][1] for v in HOST], 0)
for v in HOST:
    wl, S, at = R[v]; e = S - common; loc = np.array([np.nanmedian(e[max(k - 100, 0):k + 100]) for k in range(2048)]); mad = np.array([1.48 * np.nanmedian(np.abs(e[max(k - 100, 0):k + 100] - loc[k])) for k in range(2048)]); e = e - loc; dep = np.loadtxt(D + f"{v}_SOSS/spectrum/SOSS_ORDER1_R100.csv", delimiter=",", skiprows=1); dp = np.interp(wl, dep[:, 1], dep[:, 4] ** 2) * 1e6; er = np.interp(wl, dep[:, 1], 2 * dep[:, 4] * .5 * (dep[:, 5] + dep[:, 6])) * 1e6
    hit = np.flatnonzero((e > 5 * mad) & (e > 1e-3) & (wl > 0.86) & (wl < 2.8)); G = np.split(hit, np.flatnonzero(np.diff(hit) > 12) + 1) if hit.size else []
    print("==", v, "scatter of the share x depth: %.0f ppm at 1.4 um, %.0f at 2.4 um" % ((mad * dp)[np.nanargmin(np.abs(wl - 1.4))], (mad * dp)[np.nanargmin(np.abs(wl - 2.4))]))
    for g in G:
        k = g[np.nanargmax(e[g])]; masked = any(a - .003 < wl[k] < b + .003 for a, b in MASK.get(v, [])); w_ = max(np.ptp(g), 12)
        print("   column %d, %.3f um, row offset %+d: %.0f ppm over about %d columns = %.2f of an R=100 bin error%s" % (k, wl[k], at[k], e[k] * dp[k], w_, e[k] * dp[k] * min(1, w_ * .00098 / (wl[k] / 100)) / er[k], ", already masked" if masked else ""))
