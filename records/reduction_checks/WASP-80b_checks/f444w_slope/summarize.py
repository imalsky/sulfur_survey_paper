"""Bar slope of each refit case against the pass-bar reference (their Eureka! table) and the Pegasus fiducial.

Depths are the LSQ refits; errors are our production emcee errors (as s1_baseline.py of the HD 189733b trace),
so a case changes only the depths. Delta = fixed-weight slope of (case - LSQ base). Writes logs/summary.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib80 as F  # noqa: E402

LOG = Path(__file__).resolve().parent / "logs"
prod = F.production()
wave = prod.wave.to_numpy()
z, d_pub, e_pub = F.reference()
idx = [int(np.flatnonzero(np.isclose(z.wave, w, atol=1e-5))[0]) for w in wave]
d_pub, e_pub = d_pub[idx], e_pub[idx]
peg = np.loadtxt(
    f"{F.PAPER}/records/published_spectra/raw/zenodo_24953069/WASP80b_transmission_NIRCam444_gaussian_spot.txt", skiprows=1
)
pidx = [int(np.flatnonzero(np.isclose(peg[:, 0], w, atol=1e-5))[0]) for w in wave]
d_peg, e_peg = peg[pidx, 2] * 1e6, peg[pidx, 3] * 1e6
e_em = prod.e.to_numpy()
sigma = np.hypot(e_em, e_pub)

s = F.bar_slope(wave, prod.d.to_numpy(), e_em, d_pub, e_pub)
rows = [
    {
        "case": "production_emcee",
        "slope": s["slope"],
        "scaled_err": s["slope_err_scaled"],
        "n_scaled": s["n_sigma"],
        "unscaled_err": s["slope_err"],
        "offset": s["offset"],
        "delta_vs_lsq_base": np.nan,
        "mean_shift_vs_lsq_base": np.nan,
        "lsq_err_median": np.nan,
        "slope_vs_pegasus": F.bar_slope(wave, prod.d.to_numpy(), e_em, d_peg, e_peg)["slope"],
    }
]
base = pd.read_csv(LOG / "case_base.csv")
order = [
    "base",
    "ld_theirs",
    "ld_their_q1_our_q2",
    "ld_our_q1_their_q2",
    "ld_free",
    "orbit_epf",
    "orbit_table1",
    "sys_ypos_ywidth",
    "trim_theirs",
    "spot_unmasked",
    "spot_fleck",
    "spot_fleck_epf_orbit",
    "all_theirs",
    "all_theirs_but_ld",
    "all_theirs_but_orbit",
    "all_theirs_but_sys",
    "all_theirs_but_trim",
    "all_theirs_but_spot",
    "all_theirs_ld_free",
    "q1_free_our_q2",
    "all_theirs_q1_free_our_q2",
]
for name in order:
    f = LOG / f"case_{name}.csv"
    if not f.exists():
        continue
    c = pd.read_csv(f)
    s = F.bar_slope(wave, c.d.to_numpy(), e_em, d_pub, e_pub)
    sp = F.bar_slope(wave, c.d.to_numpy(), e_em, d_peg, e_peg)
    rows.append(
        {
            "case": name,
            "slope": s["slope"],
            "scaled_err": s["slope_err_scaled"],
            "n_scaled": s["n_sigma"],
            "unscaled_err": s["slope_err"],
            "offset": s["offset"],
            "delta_vs_lsq_base": F.fixed_slope(wave, c.d.to_numpy() - base.d.to_numpy(), sigma),
            "mean_shift_vs_lsq_base": float(np.mean(c.d - base.d)),
            "lsq_err_median": float(np.median(c.e)),
            "slope_vs_pegasus": sp["slope"],
        }
    )
out = pd.DataFrame(rows)
out.to_csv(LOG / "summary.csv", index=False)
pd.set_option("display.width", 200)
print(out.round(2).to_string(index=False))
