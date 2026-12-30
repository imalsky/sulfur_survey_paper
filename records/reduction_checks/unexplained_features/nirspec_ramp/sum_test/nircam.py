"""WASP-39b: G395H minus F322W2 in the overlap, by detector. python nircam.py (from the survey folder)."""
import numpy as np, pandas as pd
D = "data/inhouse_reductions/"; P = "records/published_spectra/pass_bar_references/WASP-39b/"
SETS = {"own": (D + "WASP-39b/spectrum/G395H_{}_R100.csv", D + "WASP-39b_F322W2/spectrum/F322W2_NRCALONG_R100.csv"), "published": (P + "G395H_{}_R100.csv", P + "F322W2_R100.csv")}


def read(f):
    t = pd.read_csv(f)
    low = {c.lower(): c for c in t.columns}
    if "rp/rs" in low:
        r, e = t["rp/rs"].values, (t["rp/rs_err_low"].values + t["rp/rs_err_hih"].values) / 2
        return t["wave"].values, r**2 * 1e6, 2 * r * e * 1e6
    print(f, list(t.columns), t.iloc[0].tolist())
    v = t.values.astype(float)
    return v[:, 0], v[:, 2] * 1e6, v[:, 3] * 1e6


for name, (g, n) in SETS.items():
    wn, dn, en = read(n)
    out = {}
    for det, win in (("NRS1", ((2.92, 3.36), (3.43, 3.72))), ("NRS2", ((3.83, 4.0),))):
        w, d, e = read(g.format(det))
        k = np.any([(w > a) & (w < b) for a, b in win], 0) & (w < wn.max())
        x = d[k] - np.interp(w[k], wn, dn)
        s = np.hypot(e[k], np.interp(w[k], wn, en))
        m = np.average(x, weights=s**-2)
        c = (((x - m) / s) ** 2).sum()
        err = (s**-2).sum() ** -0.5 * max(1, (c / max(k.sum() - 1, 1)) ** 0.5)
        out[det] = (m, err)
        print(f"{name} {det} - F322W2: {m:+.0f} +- {err:.0f} ppm ({k.sum()} bins, chi-square {c:.1f})")
    print(f"   tied: {out['NRS1'][0] - out['NRS2'][0]:+.0f} +- {np.hypot(out['NRS1'][1], out['NRS2'][1]):.0f} ppm")

print("== WASP-107b, own reductions, whole overlap (post hoc)")
for det, f in (("NRS1", "WASP-107b_F322W2/spectrum/F322W2_NRCALONG_R100.csv"), ("NRS2", "WASP-107b_F444W/spectrum/F444W_NRCALONG_R100.csv")):
    try:
        w, d, e = read(D + f"WASP-107b_G395H/spectrum/G395H_{det}_R100.csv")
        wn, dn, en = read(D + f)
    except FileNotFoundError as x:
        print(x)
        continue
    k = (w > max(wn.min(), 2.92)) & (w < wn.max())
    x, s = d[k] - np.interp(w[k], wn, dn), np.hypot(e[k], np.interp(w[k], wn, en))
    m = np.average(x, weights=s**-2)
    c = (((x - m) / s) ** 2).sum()
    print(f"{det} - {f[10:15]}: {m:+.0f} +- {(s**-2).sum() ** -0.5 * max(1, (c / (k.sum() - 1)) ** 0.5):.0f} ppm ({k.sum()} bins, chi-square {c:.0f}; depth {d[k].mean():.0f})")
