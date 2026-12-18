"""Step 1: recompute the pass-bar slope from the Stage 5 emcee medians; LSQ baseline per channel against them."""

from pathlib import Path
import glob
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib import TOP, Fitter, bar_slope, fixed_slope, load, zhang  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "logs")

rows = []
for f in glob.glob(f"{TOP}/nrcalong/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
    t = pd.read_csv(f).set_index("Parameter")
    ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
    rows.append(
        {
            "ch": ch,
            "rp": t.loc["rp", "50th"],
            "lo": t.loc["rp", "50th"] - t.loc["rp", "16th"],
            "hi": t.loc["rp", "84th"] - t.loc["rp", "50th"],
            "r0": t.loc["r0", "50th"],
            "r1": t.loc["r1", "50th"],
            "c1": t.loc["c1", "50th"],
            "r1_16": t.loc["r1", "16th"],
            "r1_84": t.loc["r1", "84th"],
        }
    )
em = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
lc = load()
z = zhang()
idx = [int(np.flatnonzero(np.isclose(z.wave_low, lo, atol=1e-5))[0]) for lo in lc["wave_low"]]
z = z.loc[idx].reset_index(drop=True)
d_pub = z["rp/rs"].to_numpy() ** 2 * 1e6
e_pub = 2 * z["rp/rs"].to_numpy() * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6
d_em = em.rp.to_numpy() ** 2 * 1e6
e_em = 2 * em.rp.to_numpy() * 0.5 * (em.lo + em.hi).to_numpy() * 1e6
wave = 0.5 * (lc["wave_low"] + lc["wave_hi"])
s = bar_slope(wave, d_em, e_em, d_pub, e_pub)
print("emcee medians vs Zhang:", {k: round(float(v), 3) for k, v in s.items()})
sigma = np.hypot(e_em, e_pub)

ls = []
for i in range(len(wave)):
    F = Fitter(lc["t"], lc["flux"][i], lc["err"][i], lc["ld_quad"][i])
    v = F.fit()
    ls.append(v)
ls = pd.DataFrame(ls)
d_ls = ls.rp.to_numpy() ** 2 * 1e6
e_ls = 2 * ls.rp.to_numpy() * ls.rp_err.to_numpy() * 1e6
s2 = bar_slope(wave, d_ls, e_em, d_pub, e_pub)
print("LSQ baseline (emcee errors) vs Zhang:", {k: round(float(v), 3) for k, v in s2.items()})
print("slope of LSQ - emcee, fixed weights: %.2f ppm/um" % fixed_slope(wave, d_ls - d_em, sigma))
tab = pd.DataFrame(
    {
        "wave": wave,
        "d_pub": d_pub,
        "e_pub": e_pub,
        "d_emcee": d_em,
        "e_emcee": e_em,
        "d_lsq": d_ls,
        "e_lsq": e_ls,
        "lsq_minus_emcee": d_ls - d_em,
        "r0_lsq": ls.r0,
        "r1_lsq": ls.r1,
        "r1_emcee": em.r1,
        "r1_16": em.r1_16,
        "r1_84": em.r1_84,
        "c1_lsq": ls.c1,
        "c1_emcee": em.c1,
        "chi2": ls.chi2,
        "n": ls.n,
        "sigma_bar": sigma,
    }
)
tab.to_csv(f"{OUT}/s1_baseline.csv", index=False)
pd.set_option("display.width", 250)
print(tab.round(3).to_string())
