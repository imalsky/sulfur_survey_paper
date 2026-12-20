"""Bar statistics of each emcee variant (mcmc_<variant>.csv) against the pinned Dyrek et al. 2024 Eureka! reference.

Two scorings: 'own' uses the variant's emcee depths and errors; 'delta' adds the variant-minus-control change to the
production depths and scales the production errors by the variant/control error ratio (removes the seed and start
differences between our control and production). Also: the control against production, each variant's change from
the control, the two outlying bins, and the significance of a quadratic in wavelength in the residuals.

usage: python stats.py VARIANT [VARIANT ...]   (writes stats.csv, stats_bins.csv)
"""

import sys

import numpy as np
import pandas as pd

from w107lib import HERE, bar, production, reference

prod = production()
ref = reference()
wave = prod.wave.to_numpy()
ctrl = pd.read_csv(HERE / "mcmc_control.csv")
dc = (ctrl.depth - prod.depth) * 1e6
print(
    f"control emcee minus production: depth rms {dc.std():.2f} mean {dc.mean():.2f} max|{dc.abs().max():.2f}| ppm; "
    f"error ratio median {np.median(ctrl.err / prod.err):.3f} ({(ctrl.err / prod.err).min():.3f}-"
    f"{(ctrl.err / prod.err).max():.3f}); shortest rp chain {ctrl.chain_over_tau_rp.min():.0f} tau"
)


def quad_sig(resid, w):
    """Delta chi2 of a quadratic over a line in wavelength, on the residuals in sigma units."""
    x = (w - w.mean()) / np.ptp(w)
    c1 = np.polyfit(x, resid, 1)
    c2 = np.polyfit(x, resid, 2)
    chi_l = np.sum((resid - np.polyval(c1, x)) ** 2)
    chi_q = np.sum((resid - np.polyval(c2, x)) ** 2)
    return chi_l - chi_q, chi_q / (len(w) - 3)


rows, bins = [], pd.DataFrame({"wave": wave})
b0 = bar(prod.depth, prod.err, ref.depth, ref.err, wave)
dq, _ = quad_sig(b0["resid"], wave)
rows.append(
    {
        "variant": "production",
        "scoring": "-",
        "median": b0["median"],
        "frac2": b0["frac2"],
        "ratio": b0["ratio"],
        "slope_sig": b0["slope_sig"],
        "offset_ppm": b0["offset_ppm"],
        "ch0": b0["resid"][0],
        "ch18": b0["resid"][18],
        "dchi2_quad": dq,
        "rms_change_ppm": 0.0,
        "mean_change_ppm": 0.0,
    }
)
bins["production"] = b0["resid"]
for v in sys.argv[1:]:
    r = pd.read_csv(HERE / f"mcmc_{v}.csv").sort_values("ch").reset_index(drop=True)
    ch = (r.depth - ctrl.depth) * 1e6
    for scoring, d, e in (
        ("own", r.depth, r.err),
        ("delta", prod.depth + (r.depth - ctrl.depth), prod.err * r.err / ctrl.err),
    ):
        b = bar(d, e, ref.depth, ref.err, wave)
        dq, _ = quad_sig(b["resid"], wave)
        rows.append(
            {
                "variant": v,
                "scoring": scoring,
                "median": b["median"],
                "frac2": b["frac2"],
                "ratio": b["ratio"],
                "slope_sig": b["slope_sig"],
                "offset_ppm": b["offset_ppm"],
                "ch0": b["resid"][0],
                "ch18": b["resid"][18],
                "dchi2_quad": dq,
                "rms_change_ppm": float(np.std(ch)),
                "mean_change_ppm": float(np.mean(ch)),
                "min_chain_tau": float(r.chain_over_tau_rp.min()),
            }
        )
        bins[f"{v}_{scoring}"] = b["resid"]
    if "u1" in r:
        print(
            f"{v}: free LD u1 median {r.u1.median():.3f} (fixed {r.u1_fixed.median():.3f}), u2 {r.u2.median():.3f} "
            f"(fixed {r.u2_fixed.median():.3f}); q1 at <0.02 or >0.98 in {int(((r.q1 < 0.02) | (r.q1 > 0.98)).sum())} "
            f"channels"
        )
    if "c2" in r:
        print(f"{v}: c2 median over channels {r.c2.median():.2e} per day^2")
out = pd.DataFrame(rows)
print(out.to_string(index=False, float_format="%.3f"))
out.to_csv(HERE / "stats.csv", index=False, float_format="%.4f")
bins.to_csv(HERE / "stats_bins.csv", index=False, float_format="%.3f")
