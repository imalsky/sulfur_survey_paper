"""Bar slope of each refit case against the pass-bar reference (their Eureka! table) and their Pegasus fiducial.

Depths are the LSQ refits; errors are our production emcee errors, so a case changes only the depths.
Delta = fixed-weight slope of (case - LSQ base). dchi2 = summed chi-square of the case minus the base (same data
only where the clip and the parameter count agree). Writes logs/summary.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib322 as F  # noqa: E402
from run_cases import CASES  # noqa: E402

LOG = Path(__file__).resolve().parent / "logs"
prod = F.production()
wave = prod.wave.to_numpy()
_, d_pub, e_pub = F.reference()
_, _, d_peg, e_peg = F.pegasus()
e_em = prod.e.to_numpy()
sigma = np.hypot(e_em, e_pub)

s = F.bar_slope(wave, prod.d.to_numpy(), e_em, d_pub, e_pub)
sp = F.bar_slope(wave, prod.d.to_numpy(), e_em, d_peg, e_peg)
rows = [
    {
        "case": "production_emcee",
        "slope": s["slope"],
        "scaled_err": s["slope_err_scaled"],
        "n_scaled": s["n_sigma"],
        "unscaled_err": s["slope_err"],
        "offset": s["offset"],
        "med_abs": s["med_abs"],
        "delta_vs_base": np.nan,
        "mean_shift": np.nan,
        "dchi2": np.nan,
        "n_better": np.nan,
        "slope_peg": sp["slope"],
        "n_scaled_peg": sp["n_sigma"],
    }
]
base = pd.read_csv(LOG / "case_base.csv")
for name in CASES:
    f = LOG / f"case_{name}.csv"
    if not f.exists():
        continue
    c = pd.read_csv(f)
    s = F.bar_slope(wave, c.d.to_numpy(), e_em, d_pub, e_pub)
    sp = F.bar_slope(wave, c.d.to_numpy(), e_em, d_peg, e_peg)
    same_n = bool(np.all(c.n == base.n))
    rows.append(
        {
            "case": name,
            "slope": s["slope"],
            "scaled_err": s["slope_err_scaled"],
            "n_scaled": s["n_sigma"],
            "unscaled_err": s["slope_err"],
            "offset": s["offset"],
            "med_abs": s["med_abs"],
            "delta_vs_base": F.fixed_slope(wave, c.d.to_numpy() - base.d.to_numpy(), sigma),
            "mean_shift": float(np.mean(c.d - base.d)),
            "dchi2": float(np.sum(c.chi2 - base.chi2)) if same_n else np.nan,
            "n_better": int(np.sum(c.chi2 < base.chi2)) if same_n else np.nan,
            "slope_peg": sp["slope"],
            "n_scaled_peg": sp["n_sigma"],
        }
    )
out = pd.DataFrame(rows)
out.to_csv(LOG / "summary.csv", index=False)
pd.set_option("display.width", 220)
print(out.round(2).to_string(index=False))
