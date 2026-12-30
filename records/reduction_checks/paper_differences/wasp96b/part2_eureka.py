"""Part 2: why is the paper's Eureka! G395H spectrum (Fig. 2, read from Zenodo 17065171
Spectra_Comparisons/NIRSpec_Compare_R300.pdf) as shallow as its exoTEDRF one?

The paper's Eureka! fits (arXiv:2604.05049 Appendix A, downloads/2604.05049.txt:549-550): Stage 4 masks binned
light-curve outliers at >5 sigma about a 20-point rolling median, five iterations; Stage 5 batman transit times a
linear in time, 4-parameter limb darkening fixed to ExoTiC-LD Stagger (Teff 5500, [M/H] 0.14, logg 4.42), orbit fixed
to Table 1, free depth, two linear terms and error inflation, emcee. The exoTEDRF fits (txt:205 "II.4"): quadratic
law with Gaussian priors (width 0.2) on Stagger values, linear slope, Table 1 orbit.

Curves on the paper's R=300 bins:
  ours   our Eureka! Stage 4 pub light curves (unclipped; their own mask holds one point)
  zen    the record's exoTEDRF light curves (clipped by exoTEDRF's Stage 3), summed on the same bins
  zenun  the same with no Stage 3 clip is not available; t230 = our exoTEDRF 2.3.0 rerun unclipped (round 2)
Fit (least squares): paper orbit, linear baseline, depth free; LD 'quad' (Stagger quadratic, fixed) or '4p'
(Stagger 4-parameter, fixed). Masks: none, 'eu20' = Eureka! 1.4 clipping.clip_outliers(sigma 5, box_width 20,
maxiters 5, boundary fill, mask) as the paper states (its 1.4 smoother is a moving mean), 'med20' = the same rule
with a 20-point rolling median.
Each set is compared bin for bin with the figure's Eureka! and exoTEDRF points and with the record's R300 table:
mean difference, its standard error over bins, and a moving-block bootstrap error (blocks of 10 integrations, the
same draws for every bin, 300 draws) of our mean depth.
usage: part2_eureka.py DET  ->  prints a table
"""
import glob
import sys

import batman
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages")
from exotic_ld import StellarLimbDarkening  # noqa: E402
from eureka.lib import clipping  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
PERIOD = 3.425256402
ORB = dict(t0=60532.28316, a=8.989022994, inc=85.34301656)
LD_DIR = P + "/data/reduction_reference_files/exotic_ld_data"
ZEN = P + "/scratch/wasp96b_gap/zen/WASP-96b_Zenodo/Light_Curves"
TAB = P + "/records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra"
FIG = P + "/records/reduction_checks/WASP-96b_checks/published_{}_R300_from_figure.csv"
R2 = P + "/scratch/wasp96b_gap/round2/out"
rng = np.random.default_rng(7)

with h5py.File(glob.glob(f"{P}/data/inhouse_reductions/WASP-96b/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]) as f:
    t = f["time"][:].astype("<f8")
    ours = f["data"][:].astype(float)
    lo, hi = f["wave_low"][:], f["wave_hi"][:]
n = len(t)
nb = len(lo)
h = fits.open(f"{ZEN}/WASP-96_{DET}_box_spectra_fullres.fits")
zw, zf, zt = h[1].data, h[3].data.astype(float), h[5].data.astype(float)
assert np.allclose(zt, t, atol=1e-5), "time grids differ"


def onbins(flux2d, wave):
    good = np.isfinite(wave)
    out = np.empty((nb, n))
    for k, (a, b) in enumerate(zip(lo, hi)):
        m = good & (wave >= a) & (wave < b)
        out[k] = np.nansum(flux2d[:, m], axis=1)
    return out


curves = {"ours": ours, "zen": onbins(zf, zw)}
t230 = np.load(f"{R2}/nom_{DET}_det.npz")["flux"]
t230c = np.load(f"{R2}/nom_{DET}_detclip.npz")["flux"]
curves["t230"] = onbins(t230, zw)  # the record's wavelength per detector column (same columns)
curves["t230clip"] = onbins(t230c, zw)

sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=LD_DIR, verbose=0, M_H=0.14, Teff=5500, logg=4.42)
LD = {"quad": [sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H") for a, b in zip(lo, hi)],
      "4p": [sld.compute_4_parameter_non_linear_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H")
             for a, b in zip(lo, hi)]}


def model_fn(law, u, tt):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = ORB["t0"], PERIOD, 0.119, ORB["a"], ORB["inc"], 0.0, 90.0
    p.limb_dark, p.u = ("quadratic", list(u)) if law == "quad" else ("nonlinear", list(u))
    return p, batman.TransitModel(p, tt)


MODELS = {(law, k): model_fn(law, LD[law][k], t) for law in LD for k in range(nb)}


def fit(y, keep, law, k, idx=None):
    p, m = MODELS[(law, k)]
    tt = t - t.mean()
    if idx is not None:
        p, m = model_fn(law, LD[law][k], t[idx])
        tt = t[idx] - t.mean()
        y, keep = y[idx], keep[idx]
    yy = y[keep] / np.median(y[keep])
    tk = tt[keep]

    def res(x):
        p.rp = x[0]
        return (x[1] + x[2] * tk) * m.light_curve(p)[keep] - yy

    s = least_squares(res, [0.119, 1.0, 0.0], x_scale=[1e-3, 1e-4, 1e-3], xtol=1e-12, ftol=1e-12)
    return s.x[0] ** 2 * 1e6


class _Log:
    def writelog(self, *a, **k):
        pass


def mask_for(c, kind):
    if kind == "none":
        return np.zeros(c.shape, bool)
    out = np.zeros(c.shape, bool)
    for k in range(nb):
        if kind == "eu20":
            out[k] = clipping.clip_outliers(c[k], _Log(), 0.0, sigma=5, box_width=20, maxiters=5,
                                            boundary="fill", fill_value="mask")[1]
        elif kind == "med20":
            d = c[k].copy()
            bad = np.zeros(n, bool)
            for _ in range(5):
                v = np.where(bad, np.nan, d)
                sm = pd.Series(v).rolling(20, center=True, min_periods=1).median().to_numpy()
                r = v - sm
                s = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
                new = bad | (np.abs(r - np.nanmedian(r)) > 5 * s)
                if (new == bad).all():
                    break
                bad = new
            out[k] = bad
    return out


fig = {k: pd.read_csv(FIG.format(k)) for k in ("eureka", "exotedrf")}
tab = pd.read_csv(f"{TAB}/WASP-96b_NIRSpec_G395H_{DET.upper()}_transmission_spectrum_PriorLD_Slope_R300.csv", comment="#")
cen = 0.5 * (lo + hi)
wcol = [c for c in tab.columns if "wave" in c.lower()][0]
dcol = "dppm"


def match(ref_w, ref_d, tol):
    """for each of our bins, the reference point whose centre lies within tol (relative) of the bin centre"""
    out = np.full(nb, np.nan)
    for k, c in enumerate(cen):
        j = np.argmin(np.abs(ref_w - c))
        if abs(ref_w[j] - c) / c < tol:
            out[k] = ref_d[j]
    return out


tabd = np.asarray(tab[dcol], float)
if np.nanmedian(tabd) < 1:
    tabd = tabd * 1e6
REF = {"figEureka": match(fig["eureka"]["wave"].values, fig["eureka"]["depth_ppm"].values, 1.3e-3),
       "figExoTEDRF": match(fig["exotedrf"]["wave"].values, fig["exotedrf"]["depth_ppm"].values, 1e-3),
       "table": match(np.asarray(tab[wcol], float), tabd, 1e-3)}
print(f"{DET}: {nb} bins; matched figEureka {np.isfinite(REF['figEureka']).sum()}, figExoTEDRF "
      f"{np.isfinite(REF['figExoTEDRF']).sum()}, table {np.isfinite(REF['table']).sum()}")

# moving-block bootstrap draws (blocks of 10 integrations), same for every bin
BL, ND = 10, 300
starts = np.arange(n - BL + 1)
draws = [np.concatenate([np.arange(s, s + BL) for s in rng.choice(starts, size=int(np.ceil(n / BL)))])[:n]
         for _ in range(ND)]
draws = [np.sort(d) for d in draws]

rows = []
SETS = [("ours", "quad", "none"), ("ours", "4p", "none"), ("ours", "4p", "eu20"), ("ours", "4p", "med20"),
        ("ours", "quad", "eu20"), ("t230", "quad", "none"), ("t230clip", "quad", "none"), ("t230clip", "4p", "eu20"),
        ("zen", "quad", "none"), ("zen", "4p", "none"), ("zen", "4p", "eu20")]
for cname, law, mk in SETS:
    c = curves[cname]
    M = mask_for(c, mk)
    d = np.array([fit(c[k], ~M[k] & np.isfinite(c[k]), law, k) for k in range(nb)])
    boot = []
    if cname in ("ours", "zen") and (law, mk) in (("4p", "eu20"), ("quad", "none")):
        for idx in draws[:ND]:
            boot.append(np.nanmean([fit(c[k], ~M[k] & np.isfinite(c[k]), law, k, idx) for k in range(nb)]))
    be = np.std(boot) if boot else np.nan
    line = f"{cname:8s} LD {law:4s} mask {mk:5s} | clipped {M.mean() * 100:5.2f}% | mean depth {np.mean(d):8.1f} (MBB +-{be:5.1f})"
    for rn, rv in REF.items():
        diff = d - rv
        ok = np.isfinite(diff)
        line += f" | -{rn} {np.mean(diff[ok]):+7.1f}+-{np.std(diff[ok], ddof=1) / np.sqrt(ok.sum()):4.1f}"
    print(line, flush=True)
    rows.append(dict(curve=cname, ld=law, mask=mk, depths=d))
np.savez(f"{P}/scratch/overnight/wasp96b/part2_{DET}.npz", cen=cen, **{f"{r['curve']}_{r['ld']}_{r['mask']}": r["depths"] for r in rows},
         **REF)
