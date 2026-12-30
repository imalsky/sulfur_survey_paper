"""F444W: their whole recipe on our Stage 4 pub light curves (their ATLAS LD, their epf orbit, their clip [[475,490]],
ypos and ywidth), with a linear trend (epf as filed: c0, c1, c1) and a quadratic one (Methods text), and the
bin-by-bin test of s_record_test.py (published minus linear refit on quadratic minus linear, lines removed).
Writes logs/s_followup_f444w_recipe.log (stdout).
"""

from pathlib import Path
import glob
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

PAPER = F.PAPER
TOP4 = f"{PAPER}/data/inhouse_reductions/WASP-107b_F444W"
REC4 = f"{F.RAW}/NIRCam_F444W_ECFs"
F.NINT, F.TOP = 625, TOP4
lc = F.load(glob.glob(f"{TOP4}/nrcalong/Stage4_pub/S4_*/ap*/*_LCData.h5")[0])
nch = len(lc["wave_low"])
prod = F.production()
z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/WASP-107b/F444W_Welbanks.csv")
keep = np.isin(np.round(z.wave_low, 4), np.round(lc["wave_low"], 4))
z = z[keep].reset_index(drop=True)
rp = z["rp/rs"].to_numpy()
d_pub = rp**2 * 1e6
e_pub = 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6
u_th = F.q_to_u(np.loadtxt(f"{REC4}/LDCoeffs_ATLAS_F444W_nl77.txt"))[keep]
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
sig = np.hypot(e_prod, e_pub)
x = wave - wave.mean()
base = pd.read_csv(Path(__file__).resolve().parent / "logs/f444w_case_base.csv").d.to_numpy()
CLIP = [(475, 490)]
out = {}
for name, kw in (
    ("all_linear", dict(u=u_th, quad=False)),
    ("all_quad", dict(u=u_th, quad=True)),
    ("all_quad_our_ld", dict(u=lc["ld_quad"], quad=True)),
    ("all_linear_our_ld", dict(u=lc["ld_quad"], quad=False)),
):
    d = []
    for ch in range(nch):
        v = F.Fitter(
            lc, ch, kw["u"][ch], orbit=F.THEIR_ORBIT, clips=CLIP, ypos=True, ywidth=True, quad=kw["quad"]
        ).fit()
        d.append(v["rp"] ** 2 * 1e6)
    out[name] = np.array(d)
    s = F.bar_slope(wave, out[name], e_prod, d_pub, e_pub)
    print(
        f"{name:18s} slope {s['slope']:+6.1f} +- {s['slope_err_scaled']:4.1f} = {s['n_sigma']:.2f}, median "
        f"{s['med_abs']:.3f}, delta from base {F.fixed_slope(wave, out[name] - base, sig):+.1f}"
    )


def detrend(y):
    return y - np.polyval(np.polyfit(x, y, 1, w=1 / sig), x)


a = detrend(d_pub - out["all_linear"])
b = detrend(out["all_quad"] - out["all_linear"])
k = np.sum(a * b / sig**2) / np.sum(b * b / sig**2)
ch = np.sum(((a - k * b) / sig) ** 2) / (len(a) - 3)
print(
    f"bin-by-bin coefficient (0: linear, shared-noise fraction: quadratic) {k:+.2f} +- "
    f"{np.sqrt(ch / np.sum(b * b / sig**2)):.2f}"
)
