"""Bar statistics of each Stage 1-3 variant against the pinned Dyrek et al. 2024 Eureka! reference, as the trace
defined them (../stats.py, ../extra.py, ../quad_refs.py).

Scorings: 'own' = the variant's emcee depths and errors; 'delta' = production + (variant - ctrl), production errors
times variant/ctrl (removes the difference between our rerun of the production recipe and production itself).
Statistics: compare.py group_bar (median |resid|, fraction beyond 2 sigma, error ratio, offset, slope), the chi-square
gain of a quadratic over a line in wavelength on the residuals (published pairs 0.2-3.3, production 14.5), and the
feature amplitude b: ours = a + b * reference with errors in both (published pairs 0.90-0.97, production 0.80-0.84).

usage: python stats13.py ctrl VARIANT [VARIANT ...]   (prints; writes stats13.csv, stats13_bins.csv)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from w107lib import bar, production, reference  # noqa: E402


def quad_sig(resid, w):  # ../stats.py
    x = (w - w.mean()) / np.ptp(w)
    c1, c2 = np.polyfit(x, resid, 1), np.polyfit(x, resid, 2)
    return np.sum((resid - np.polyval(c1, x)) ** 2) - np.sum((resid - np.polyval(c2, x)) ** 2)


def slope_b(y, ey, x, ex):  # ../extra.py: y = a + b x, errors in both, iterated
    b = 1.0
    for _ in range(50):
        w = 1 / (ey**2 + (b * ex) ** 2)
        xm, ym = np.sum(w * x) / np.sum(w), np.sum(w * y) / np.sum(w)
        b_new = np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm) ** 2)
        if abs(b_new - b) < 1e-8:
            break
        b = b_new
    return b, 1 / np.sqrt(np.sum(w * (x - xm) ** 2))


def slope_b_line(y, ey, x, ex, w):
    """b of y = a + s (w - mean w) + b x, errors in both (iterated): the amplitude with a tilt in wavelength removed,
    since a tilt of ours alone moves slope_b."""
    b, t = 1.0, w - w.mean()
    for _ in range(50):
        wt = 1 / (ey**2 + (b * ex) ** 2)
        A = np.column_stack([np.ones_like(x), t, x]) * np.sqrt(wt)[:, None]
        coef, *_ = np.linalg.lstsq(A, y * np.sqrt(wt), rcond=None)
        if abs(coef[2] - b) < 1e-8:
            break
        b = coef[2]
    return b, float(np.sqrt(np.linalg.inv(A.T @ A)[2, 2]))


prod = production()
ref = reference()
wave = prod.wave.to_numpy()
D = pd.read_csv(HERE.parent / "refs_dyrek_three.csv").iloc[2:36].reset_index(drop=True)
assert np.allclose(D.eureka_ppm.to_numpy(), ref.depth.to_numpy() * 1e6, atol=0.6), "reference rows do not match"
mean3 = ((D.eureka_ppm + D.cascade_ppm + D.teatro_ppm) / 3).to_numpy()
mean3_e = (np.sqrt(D.eureka_err_ppm**2 + D.cascade_err_ppm**2 + D.teatro_err_ppm**2) / 3).to_numpy()


def score(name, scoring, d, e):
    b = bar(d, e, ref.depth, ref.err, wave)
    amp, eamp = slope_b(np.asarray(d) * 1e6, np.asarray(e) * 1e6, D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy())
    amp3, _ = slope_b(np.asarray(d) * 1e6, np.asarray(e) * 1e6, mean3, mean3_e)
    ampl, eampl = slope_b_line(
        np.asarray(d) * 1e6, np.asarray(e) * 1e6, D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy(), wave
    )
    row = {
        "variant": name,
        "scoring": scoring,
        "median": b["median"],
        "frac2": b["frac2"],
        "ratio": b["ratio"],
        "slope_ppm_um": b["slope_ppm_um"],
        "slope_sig": b["slope_sig"],
        "offset_ppm": b["offset_ppm"],
        "dchi2_quad": quad_sig(b["resid"], wave),
        "b_eureka": amp,
        "b_eureka_err": eamp,
        "b_mean3": amp3,
        "b_line": ampl,
        "b_line_err": eampl,
    }
    return row, b["resid"]


rows, bins = [], pd.DataFrame({"wave": wave})
r, bins["production"] = score("production", "-", prod.depth, prod.err)
rows.append(r)
ctrl = pd.read_csv(HERE / f"mcmc_{sys.argv[1]}.csv").sort_values("ch").reset_index(drop=True)
dc = (ctrl.depth - prod.depth) * 1e6
print(
    f"ctrl minus production: depth rms {dc.std():.2f} mean {dc.mean():.2f} max|{dc.abs().max():.2f}| ppm; error ratio "
    f"median {np.median(ctrl.err / prod.err):.3f}; shortest rp chain {ctrl.chain_over_tau_rp.min():.1f} tau"
)
for v in sys.argv[1:]:
    t = pd.read_csv(HERE / f"mcmc_{v}.csv").sort_values("ch").reset_index(drop=True)
    ch = (t.depth - ctrl.depth) * 1e6
    for scoring, d, e in (
        ("own", t.depth, t.err),
        ("delta", prod.depth + (t.depth - ctrl.depth), prod.err * t.err / ctrl.err),
    ):
        r, bins[f"{v}_{scoring}"] = score(v, scoring, d, e)
        r.update(
            rms_change_ppm=float(ch.std()),
            mean_change_ppm=float(ch.mean()),
            err_change=float(np.median(t.err / ctrl.err)),
            min_chain_tau=float(t.chain_over_tau_rp.min()),
        )
        rows.append(r)
    # where the change sits: its correlation with the Dyrek-minus-ours difference and with the spectrum itself
    gap = (ref.depth - prod.depth).to_numpy() * 1e6
    print(
        f"{v}: change vs (Dyrek - production) corr {np.corrcoef(ch, gap)[0, 1]:+.2f}; change vs Dyrek spectrum corr "
        f"{np.corrcoef(ch, D.eureka_ppm)[0, 1]:+.2f}; change 5-7 um mean {ch[wave < 7].mean():+.1f}, 7-10 um "
        f"{ch[wave >= 7].mean():+.1f} ppm"
    )
for name in ("cascade", "teatro"):
    y, ey = D[f"{name}_ppm"].to_numpy(), D[f"{name}_err_ppm"].to_numpy()
    print(
        f"published {name} on Eureka!: b {slope_b(y, ey, D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy())[0]:.3f}, "
        f"b_line {slope_b_line(y, ey, D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy(), wave)[0]:.3f}"
    )
out = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(out.to_string(index=False, float_format="%.3f"))
out.to_csv(HERE / "stats13.csv", index=False, float_format="%.4f")
bins.to_csv(HERE / "stats13_bins.csv", index=False, float_format="%.3f")
