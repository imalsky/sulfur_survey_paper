"""How large the low bins at the blue end of NIRCam F322W2 are with the correlated errors, and whether cool spots on the star make them."""
import glob
import numpy as np
import pandas as pd
from astropy.io import fits
E = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/unknowns/evidence/"
D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
G = "/home/imalsky/VULCAN_Project/vulcan-jwst-tool/data/cdbs/grid/phoenix/phoenixm00/"
P = {"wasp80b": ("WASP-80b", 4143, 4.5), "gj3470b": ("GJ3470b", 3600, 4.5), "hd189733b": ("HD189733b", 5050, 4.5), "hd209458b": ("HD209458b", 6070, 4.5)}
def star(T, wl):
    out = []
    for t in (int(T // 100 * 100), int(T // 100 * 100) + 100):
        h = fits.open(G + "phoenixm00_%d.fits" % t)[1].data
        w = h["WAVELENGTH"] / 1e4
        out.append(np.array([np.trapz(h["g45"][(w >= a) & (w <= b)] , w[(w >= a) & (w <= b)]) / (b - a) if ((w >= a) & (w <= b)).sum() > 1 else np.interp((a + b) / 2, w, h["g45"]) for a, b in wl]))
    x = T / 100 - T // 100
    return (1 - x) * out[0] + x * out[1]
for p, (v, T, _) in P.items():
    f = pd.read_csv(E + p + "_fit.csv"); f = f[f.group == "F322W2"].reset_index(drop=True); n = len(f)
    C = pd.read_csv(glob.glob(D + v + "_F322W2/spectrum/*corr*")[0]).values[:, -47:].astype(float)[:n, :n]
    s = f.sigma_ppm.to_numpy(); C = C * s[:, None] * s; Ci = np.linalg.inv(C)
    r = (f.depth_ppm - f.model_ppm - f.offset_ppm).to_numpy(); m = f.model_ppm.to_numpy(); wl = f[["wl_lo_um", "wl_hi_um"]].to_numpy(); c = wl.mean(1)
    def ls(cols):
        A = np.array(cols, float).T; V = np.linalg.inv(A.T @ Ci @ A); b = V @ A.T @ Ci @ r; z = r - A @ b
        return b, np.sqrt(np.diag(V)), z @ Ci @ z
    one = np.ones(n); b0 = ls([one])
    print(p, "chi2 %.1f for %d" % (b0[2], n - 1))
    for name, k in (("first five bins", np.arange(n) < 5), ("first seven", np.arange(n) < 7), ("2.86+2.89", np.isin(np.arange(n), (15, 16))), ("2.89", np.arange(n) == 16), ("amplifier 2 above 1", c > 2.893)):
        b = ls([one, k]); print("   %-20s %+.0f +- %.0f, chi2 falls %.1f" % (name, b[0][1], b[1][1], b0[2] - b[2]))
    # largest chi2 gain of any run of five neighbouring bins in simulated noise
    rng = np.random.default_rng(1); L = np.linalg.cholesky(C); sim = L @ rng.standard_normal((n, 4000))
    def gain(y, w):
        o = one @ Ci; y = y - (o @ y) / (o @ one); best = 0
        for i in range(n - w + 1):
            k = np.zeros(n); k[i:i + w] = 1; k = k - (o @ k) / (o @ one); q = k @ Ci
            best = np.maximum(best, (q @ y) ** 2 / (q @ k))
        return best
    for w in (1, 5, 7):
        g = gain(r[:, None], w)[0]; print("   best run of %d bins anywhere gains %.1f, chance in noise %.3f" % (w, g, (gain(sim, w) >= g).mean()))
    ph = star(T, wl)
    for dT in (400, 700, 1000, 1300):
        if T - dT < 2400: continue
        q = 1 - star(T - dT, wl) / ph
        for cover in (0.1,):
            k = m * cover * q / (1 - cover * q)
            b = ls([one, k]); b2 = ls([one, k, m - m.mean()])
            print("   spots %d K cooler: cover x10%%: %+.1f +- %.1f gain %.1f; with free feature size %+.1f gain %.1f; shape first5-next8 at 10%%: %+.0f ppm" % (dT, b[0][1], b[1][1], b0[2] - b[2], b2[0][1], b0[2] - b2[2], k[:5].mean() - k[7:15].mean()))
