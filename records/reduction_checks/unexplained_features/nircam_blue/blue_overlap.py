"""Does NIRCam F322W2 read shallow at 2.45-2.58 um on other faint stars? F322W2 minus NIRISS (and PRISM) over 2.45-2.85 um on WASP-107b and WASP-39b."""
import glob
import numpy as np
import pandas as pd
D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/"
def ours(d, stem):
    t = glob.glob(D + d + "/spectrum/" + stem + "_total_err.csv")
    s = pd.read_csv(t[0] if t else D + d + "/spectrum/" + stem + ".csv"); r = s["rp/rs"].to_numpy()
    e = r * (s["rp/rs_err_low"].abs() + s["rp/rs_err_hih"].abs()).to_numpy() * 1e6
    return s.wave_low.to_numpy(), s.wave_hig.to_numpy(), r**2 * 1e6, e
def rebin(a, lo, hi):
    w = np.clip(np.minimum(a[1][None], hi[:, None]) - np.maximum(a[0][None], lo[:, None]), 0, None)
    ok = w.sum(1) > 0.9 * (hi - lo); w = w / np.where(w.sum(1) > 0, w.sum(1), 1)[:, None]
    return np.where(ok, w @ a[2], np.nan), np.sqrt((w**2) @ a[3]**2)
print(pd.read_csv(D + "WASP-107b_F322W2/spectrum/F322W2_NRCALONG_R100.csv").columns.tolist(), pd.read_csv(D + "WASP-107b_F322W2/spectrum/F322W2_NRCALONG_R100_total_err.csv").columns.tolist())
def show(name, a, b):
    lo, hi = a[0], a[1]; d, e = rebin(b, lo, hi); q = a[2] - d; s = np.hypot(a[3], e); k = np.isfinite(q) & (lo < 2.86)
    w = s**-2; i = np.arange(len(q)); f = k & (i < 5); g = k & (i >= 7) & (i < 16)
    m = lambda z: ((q * w)[z].sum() / w[z].sum(), w[z].sum()**-0.5)
    print(name, "first five %+.0f +- %.0f, bins 8-16 %+.0f +- %.0f, contrast %+.0f +- %.0f" % (m(f) + m(g) + (m(f)[0] - m(g)[0], np.hypot(m(f)[1], m(g)[1]))), " per bin", " ".join("%+.0f(%.0f)" % (x, y) for x, y in zip(q[k], s[k])))
for p in ("WASP-107b", "WASP-39b"):
    n, s = ours(p + "_F322W2", "F322W2_NRCALONG_R100"), ours(p + "_SOSS", "SOSS_ORDER1_R100")
    print(p, "median errors at the blue end", np.median(n[3][:7]).round(), "NIRISS to", s[1].max())
    show("  F322W2 - NIRISS", n, s)
def pub(f):
    s = pd.read_csv(R + "pass_bar_references/" + f); r = s["rp/rs"].to_numpy()
    return s.wave_low.to_numpy(), s.wave_hig.to_numpy(), r**2 * 1e6, r * (s["rp/rs_err_low"].abs() + s["rp/rs_err_hih"].abs()).to_numpy() * 1e6
grid = lambda a, n: (n[0], n[1]) + rebin(a, n[0], n[1])
print("published against each other and against ours, on our F322W2 bins")
for p, fn, fs in (("WASP-107b", "F322W2_Welbanks.csv", "SOSS_order1_Krishnamurthy.csv"), ("WASP-39b", "F322W2_R100.csv", "SOSS_order1_Carter.csv")):
    n, s = ours(p + "_F322W2", "F322W2_NRCALONG_R100"), ours(p + "_SOSS", "SOSS_ORDER1_R100")
    pn, ps = grid(pub(p + "/" + fn), n), pub(p + "/" + fs)
    show(p + " published NIRCam - published NIRISS", pn, ps); show("  published NIRCam - our NIRISS", pn, s); show("  our NIRCam - published NIRISS", n, ps); show("  our NIRCam - published NIRCam", n, pub(p + "/" + fn)); show("  our NIRISS - published NIRISS", grid(s, n), ps)
