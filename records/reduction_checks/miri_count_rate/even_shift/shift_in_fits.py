"""Even MIRI shift of the five planets against the models of their own fits, as fitted and with both count effects off.

usage, from the survey folder: python <this file> > shift_in_fits.log   (workspace python)
Printed in ppm, per cent of the depth and scale heights. Reads the model spectra of saved samples from a scratch folder.
"""

import glob, numpy as np, pandas as pd

D = "/scratch/imalsky/unknowns/"
O = "/home/imalsky/VULCAN_Project/vulcan-retrieval/output/survey/"
V = "data/inhouse_reductions/"
P = {
    "hd209458b": ("HD209458b", 1100, 0.69, 1.36, 1.19),
    "wasp80b": ("WASP-80b", 800, 0.54, 1.0, 0.586),
    "wasp107b": ("WASP-107b", 720, 0.096, 0.94, 0.67),
    "wasp39b": ("WASP-39b", 950, 0.28, 1.27, 0.93),
    "hatp12b": ("HAT-P-12b", 830, 0.21, 0.96, 0.70),
}
rows = []
for c, (v, T, M, Rp, Rs) in P.items():
    if c in ("hd209458b", "wasp80b"):
        o = np.load(O + f"{c}_all_nautilus/observations.npz")
        r = np.load(D + f"rew/{c}_final.npz")
        fs = sorted(glob.glob(D + f"rew/{c}_mu_*of5.npz"))
        k = np.concatenate([np.load(f)["k"] for f in fs])
        mu = np.concatenate([np.load(f)["mu"] for f in fs])
        w = r["iw"][k]
    else:
        o = np.load(D + f"ck/{c}.obs.npz")
        q = np.load(D + f"ck/{c}_mu.npz")
        mu = q["mu"]
        lw = q["log_l"] - q["log_l"].max()
        w = np.exp(lw / 4)
    w = w / w.sum()
    g = o["group"].astype(str)
    s = o["sigma"]
    C = o["correlation"] * np.outer(s, s)
    d = o["depth"]
    m = g == "MIRI"
    wl = o["wl"][m]
    S = pd.read_csv(V + f"{v}_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100_shared_err.csv")
    a, b = (np.interp(wl, S["wave"], S[f"rp/rs_{q}"] * 2 * S["rp/rs"]) for q in ("after_reset", "count_rate"))

    rm = (w @ (d - mu))[m]
    Cm = C[np.ix_(m, m)]
    sc = [("as fitted", rm, Cm), ("both taken off", rm + a + b, Cm + 0.3**2 * np.outer(a, a) + 0.4**2 * np.outer(b, b))]
    H = 1.380649e-23 * T / (2.35 * 1.6605e-27 * 6.674e-11 * M * 1.898e27 / (Rp * 7.1492e7) ** 2)
    ph = 2 * Rp * 7.1492e7 * H / (Rs * 6.957e8) ** 2 * 1e6
    for tag, y, K in sc:
        Ki = np.linalg.inv(K)
        u = np.ones(m.sum())
        W = u @ Ki @ u
        off = u @ Ki @ y / W
        sp = np.sqrt(w @ (((d - mu)[:, m] @ Ki @ u / W) - (w @ ((d - mu)[:, m] @ Ki @ u / W))) ** 2)
        sd = np.hypot(sp, W**-0.5)
        D0 = d[m].mean()
        chi = (y - off) @ Ki @ (y - off)
        print(
            f"{c:10s} {tag:15s} {off * 1e6:+.0f} +- {sd * 1e6:.0f} ppm = {off / D0 * 100:+.2f} +- {sd / D0 * 100:.2f} %"
            f" = {off * 1e6 / ph:+.2f} +- {sd * 1e6 / ph:.2f} H (H = {ph:.0f} ppm), chi2 of the shape"
            f" {chi:.0f}/{m.sum() - 1}; mean corrections {a.mean() * 1e6:.0f} {b.mean() * 1e6:.0f}"
        )
        rows.append((tag, off / D0 * 100, sd / D0 * 100, off * 1e6 / ph, sd * 1e6 / ph))
for tag in ("as fitted", "both taken off"):
    t = np.array([r[1:] for r in rows if r[0] == tag])
    for n, i in (("%", 0), ("H", 2)):
        p = t[:, i + 1] ** -2
        a = (t[:, i] * p).sum() / p.sum()
        spread = (((t[:, i] - a) / t[:, i + 1]) ** 2).sum()
        print(
            f"{tag} common {a:+.2f} +- {p.sum() ** -0.5:.2f} {n}, chi2 {spread:.1f} for 4;"
            f" against zero {((t[:, i] / t[:, i + 1]) ** 2).sum():.1f} for 5",
        )
