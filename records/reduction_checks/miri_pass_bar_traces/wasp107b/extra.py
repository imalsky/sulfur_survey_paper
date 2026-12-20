"""Follow-up checks on the WASP-107b MIRI trace.

1. Amplitude: fit ours = a + b * reference (weighted by the quadrature errors), both directions, against Dyrek's
   Eureka!, CASCADe, TEATRO, their mean, and Welbanks (33 bins): are our spectral features muted (b < 1)?
2. welb_all and production scored against Welbanks's own spectrum (33 bins).
3. Depth change alone: variants' depths with the production errors (ldfree, ld_c2, ld_orb, dyrek_all, c2).
4. Chain lengths: the channel with the shortest rp chain in each free-LD variant.

usage: python extra.py   (prints; run after the mcmc_*.csv files exist)
"""

import numpy as np
import pandas as pd

from stats import quad_sig
from w107lib import HERE, bar, production, reference

prod = production()
ref = reference()
wave = prod.wave.to_numpy()
ctrl = pd.read_csv(HERE / "mcmc_control.csv")
D = pd.read_csv(HERE / "refs_dyrek_three.csv").iloc[2:36].reset_index(drop=True)
W = pd.read_csv(HERE / "refs_welbanks.csv").iloc[0:33].reset_index(drop=True)
s = slice(1, 34)


def slope_b(y, ey, x, ex):
    """Weighted straight line y = a + b x with sigma = hypot(ey, b ex) iterated (errors in both)."""
    b = 1.0
    for _ in range(50):
        w = 1 / (ey**2 + (b * ex) ** 2)
        xm, ym = np.sum(w * x) / np.sum(w), np.sum(w * y) / np.sum(w)
        b_new = np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm) ** 2)
        if abs(b_new - b) < 1e-8:
            break
        b = b_new
    eb = 1 / np.sqrt(np.sum(w * (x - xm) ** 2))
    return b, eb


def simple_b(y, ey, x):
    """Weighted least squares of y on x with y's errors only (biased low by noise in x)."""
    w = 1 / ey**2
    xm, ym = np.sum(w * x) / np.sum(w), np.sum(w * y) / np.sum(w)
    return np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm) ** 2)


O, Oe = prod.depth.to_numpy() * 1e6, prod.err.to_numpy() * 1e6
mean3 = ((D.eureka_ppm + D.cascade_ppm + D.teatro_ppm) / 3).to_numpy()
mean3_e = (np.sqrt(D.eureka_err_ppm**2 + D.cascade_err_ppm**2 + D.teatro_err_ppm**2) / 3).to_numpy()
print("1. amplitude of ours against each reference: b (errors in both), b of ours on ref, 1/(b of ref on ours)")
refs = {
    "Eureka!": (D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy(), slice(None)),
    "CASCADe": (D.cascade_ppm.to_numpy(), D.cascade_err_ppm.to_numpy(), slice(None)),
    "TEATRO": (D.teatro_ppm.to_numpy(), D.teatro_err_ppm.to_numpy(), slice(None)),
    "mean of Dyrek's three": (mean3, mean3_e, slice(None)),
    "Welbanks": (W.depth_ppm.to_numpy(), W.err_ppm.to_numpy(), s),
}
for name, (r, re, sl) in refs.items():
    o, oe = O[sl], Oe[sl]
    b, eb = slope_b(o, oe, r, re)
    b1 = simple_b(o, oe, r)
    b2 = 1 / simple_b(r, re, o)
    print(f"  {name:22s} b {b:.3f} +- {eb:.3f}   ours-on-ref {b1:.3f}   1/(ref-on-ours) {b2:.3f}")
for name, (r, re, _) in list(refs.items())[:3]:
    if name == "Eureka!":
        continue
    b, eb = slope_b(r, re, D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy())
    print(f"  published: {name} on Eureka!  b {b:.3f} +- {eb:.3f}")
b, eb = slope_b(
    W.depth_ppm.to_numpy(), W.err_ppm.to_numpy(), D.eureka_ppm.to_numpy()[s], D.eureka_err_ppm.to_numpy()[s]
)
print(f"  published: Welbanks on Eureka!  b {b:.3f} +- {eb:.3f}")
for v in ("dyrek_all", "welb_all"):
    r = pd.read_csv(HERE / f"mcmc_{v}.csv")
    d = O + (r.depth - ctrl.depth).to_numpy() * 1e6
    b, eb = slope_b(d, Oe, D.eureka_ppm.to_numpy(), D.eureka_err_ppm.to_numpy())
    print(f"  {v} against Eureka!  b {b:.3f} +- {eb:.3f}")

print("\n2. against Welbanks's own spectrum (33 bins)")
for v in ("production", "welb_all"):
    if v == "production":
        d, e = O[s], Oe[s]
    else:
        r = pd.read_csv(HERE / f"mcmc_{v}.csv")
        d = (O + (r.depth - ctrl.depth).to_numpy() * 1e6)[s]
        e = (Oe * (r.err / ctrl.err).to_numpy())[s]
    bb = bar(d / 1e6, e / 1e6, W.depth_ppm.to_numpy() / 1e6, W.err_ppm.to_numpy() / 1e6, wave[s])
    print(
        f"  {v:10s} median {bb['median']:.3f} frac2 {bb['frac2']:.3f} ratio {bb['ratio']:.3f} "
        f"offset {bb['offset_ppm']:.1f} slope {bb['slope_ppm_um']:.1f} ({bb['slope_sig']:.2f})"
    )

print("\n3. depth change only (production errors) against the Dyrek Eureka! reference")
for v in ("c2", "ldfree", "ld_orb", "ld_c2", "dyrek_all"):
    r = pd.read_csv(HERE / f"mcmc_{v}.csv")
    d = prod.depth.to_numpy() + (r.depth - ctrl.depth).to_numpy()
    bb = bar(d, prod.err, ref.depth, ref.err, wave)
    dq, red = quad_sig(bb["resid"], wave)
    print(
        f"  {v:10s} median {bb['median']:.3f} frac2 {bb['frac2']:.3f} ch0 {bb['resid'][0]:.2f} ch18 "
        f"{bb['resid'][18]:.2f} dchi2_quad {dq:.2f} (F {dq / red:.1f}) offset {bb['offset_ppm']:.1f}"
    )
bb = bar(prod.depth, prod.err, ref.depth, ref.err, wave)
dq, red = quad_sig(bb["resid"], wave)
print(f"  {'production':10s} dchi2_quad {dq:.2f} (F {dq / red:.1f}, reduced chi2 about the quadratic {red:.2f})")

print("\n4. shortest rp chain per variant (autocorrelation times) and its channel")
for v in ("ldfree", "ld_orb", "ld_c2", "dyrek_all"):
    r = pd.read_csv(HERE / f"mcmc_{v}.csv")
    k = int(r.chain_over_tau_rp.idxmin())
    print(
        f"  {v:10s} ch{int(r.ch[k]):02d} {r.chain_over_tau_rp[k]:.1f}; ch0 {r.chain_over_tau_rp[0]:.1f}, "
        f"ch18 {r.chain_over_tau_rp[18]:.1f}; channels under 20: {int((r.chain_over_tau_rp < 20).sum())}"
    )
