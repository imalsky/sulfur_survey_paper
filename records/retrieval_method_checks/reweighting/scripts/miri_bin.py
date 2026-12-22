"""Shift of a MIRI run's posterior when its 6.75-7.00 um data are dropped or raised, by reweighting its picked rows.

    python miri_bin.py NAME [PPM ...]      after spectra.npz; PPM: amounts added to the bins inside 6.75-7.00 um

The likelihood is the run's: Gaussian, each non-reference group's offset integrated over +-600 ppm. Shifts are in
posterior standard deviations with bootstrap errors; the last columns are medians.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr, logsumexp

HERE = Path(__file__).resolve().parent
OFF = 600e-6
LO, HI = 6.75, 7.00  # um
REFIT = {  # the bin with only the bad row masked, production fit: old depth, new depth, new error, ppm
    "hd209458b": (14078, 14352, 52), "wasp107b": (20333, 20531, 61), "hatp12b": (18252, 18472, 125), "wasp39b": (21346, 21320, 142), "wasp80b": (29532, 29502, 82),
}
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz", "Mie": "log10X_mie"}


def log_l(mu, d, sig, g, ref, keep):
    """ln L per row over the kept bins, offsets integrated (constants that do not depend on the row dropped)."""
    out = np.zeros(len(mu))
    for k in dict.fromkeys(g):
        q = (g == k) & keep
        r, w = d[q] - mu[:, q], 1 / sig[q] ** 2
        out -= 0.5 * (r * r * w).sum(1)
        if k != ref:
            a, s = (r * w).sum(1) / w.sum(), w.sum() ** -0.5
            hi, lo = log_ndtr((OFF - a) / s), log_ndtr((-OFF - a) / s)
            out += 0.5 * a * a * w.sum() + hi + np.log1p(-np.exp(np.minimum(lo - hi, -1e-12)))
    return out


def wmed(x, w):
    """Return the weighted median."""
    o = np.argsort(x)
    return np.interp(0.5, np.cumsum(w[o]), x[o])


def main():
    """Print the shifts of one run."""
    name, ppm = sys.argv[1], [float(v) for v in sys.argv[2:]]
    run = HERE / "runs" / name
    s, r, o = np.load(run / "spectra.npz"), np.load(run / "rows.npz"), np.load(run / "observations.npz")
    ref = json.loads((run / "config.nas.json").read_text())["offset_reference"]
    mu, iw = s["mu"], r["iw"] / r["iw"].sum()
    th, names = (s["theta"], s["names"]) if "theta" in s.files else (r["theta"], r["names"])
    names = [str(k) for k in names]
    d, sig, g, wl = o["depth"], o["sigma"], o["group"].astype(str), o["wl"]
    bins = (o["wl_lo"] >= LO - 0.01) & (o["wl_hi"] <= HI + 0.01)
    rest, every = np.logical_not(bins), np.ones(len(d), bool)
    print(name, "rows", len(mu), "ESS", round(1 / (iw**2).sum()), "groups", dict(zip(*np.unique(g, return_counts=True))),
          "bins changed", [(round(float(a), 3), round(float(b), 3)) for a, b in zip(o["wl_lo"][bins], o["wl_hi"][bins])])
    base = log_l(mu, d, sig, g, ref, every)
    print("  spread of (this ln L minus the run's)", np.ptp(base - r["log_l"]))
    res = d - iw @ mu
    for k in np.flatnonzero(bins | np.roll(bins, 1) | np.roll(bins, -1)):
        print(f"  {wl[k]:.3f} um {g[k]}: data minus mean model {1e6 * res[k]:+.0f} +- {1e6 * sig[k]:.0f} ppm (before the offset)")
    rng = np.random.default_rng(0)
    boot = rng.integers(0, len(iw), (300, len(iw)))
    old, new, err = REFIT[name.split("_")[0]]
    cases = [("dropped", d, sig, rest), *[(f"raised {p:.0f} ppm", d + 1e-6 * p * bins, sig, every) for p in ppm]]
    if abs(1e6 * d[bins][0] - old) < 1:
        cases.append(("refitted", np.where(bins, 1e-6 * new, d), np.where(bins, 1e-6 * err, sig), every))
    else:
        print(f"  this run's bin is {1e6 * d[bins][0]:.0f} ppm, not the survey's {old}: the refitted value is applied as a shift of {new - old} ppm")
        cases.append(("refit shift", d + 1e-6 * (new - old) * bins, sig, every))
    for lab, dd, ss, keep in cases:
        lw = np.log(iw) + log_l(mu, dd, ss, g, ref, keep) - base
        w = np.exp(lw - logsumexp(lw))
        txt = []
        for q, k in PAR.items():
            if k not in names:
                continue
            x = th[:, names.index(k)]
            m0 = iw @ x
            sd = np.sqrt(iw @ (x - m0) ** 2)
            b = np.std([(w[j] @ x[j]) / w[j].sum() - (iw[j] @ x[j]) / iw[j].sum() for j in boot]) / sd
            txt.append(f"{q} {(w @ x - m0) / sd:+.2f}+-{b:.2f} (x{np.sqrt(w @ (x - w @ x) ** 2) / sd:.2f}; {wmed(x, iw):.3g}->{wmed(x, w):.3g})")
        print(f"  {lab:16s} ESS {1 / (w**2).sum():5.0f}  " + "  ".join(txt))


if __name__ == "__main__":
    main()
