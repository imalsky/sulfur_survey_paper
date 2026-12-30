"""Step 0: production bar statistics, the reference against its sources, the least-squares base refit, and the
shape of ours minus theirs (blocks, ends removed, against 1/flux).

usage: s0_base.py   (writes logs/s0_base.log, logs/case_base_<det>.csv)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

out = open(fl.LOGS / "s0_base.log", "w")


def say(*a):
    """Print to the terminal and the log."""
    print(*a)
    print(*a, file=out)


def line(tag, s):
    """Log one set of bar statistics."""
    say(
        f"{tag}: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f} scaled, "
        f"{s['n_sigma_unscaled']:.2f} unscaled), offset {s['offset']:+.1f}, med {s['med_abs']:.3f}, "
        f"frac2 {s['frac2']:.3f}, ratio {s['ratio']:.3f}"
    )


# The reference against the Zenodo record of the paper (Fig. 2 data) and the archive table
ZEN = f"{fl.PAPER}/records/published_spectra/raw/zenodo_10891400"
zen = pd.read_csv(f"{ZEN}/Sing_2024_Fig2_WASP107b_transit_spec_data.csv")
zen.columns = ["wc", "hw", "rp", "rpe"]
refs = pd.concat(
    [
        pd.read_csv(f"{fl.PAPER}/records/published_spectra/pass_bar_references/WASP-107b/G395H_{d}_Sing.csv")
        for d in ("NRS1", "NRS2")
    ],
    ignore_index=True,
)
say(f"Zenodo Fig. 2 rows {len(zen)}, reference rows {len(refs)}")
dd = (refs["rp/rs"] ** 2 - zen.rp**2) * 1e6
de = (2 * refs["rp/rs"] * refs["rp/rs_err_low"] - 2 * zen.rp * zen.rpe) * 1e6
say(
    f"reference minus Zenodo: depth max |d| {dd.abs().max():.3f} ppm, error max |d| {de.abs().max():.3f} ppm; "
    f"centre max |d| {np.abs(refs.wave - zen.wc).max() * 1e4:.3f} A; low edge max |d| "
    f"{np.abs(refs.wave_low - (zen.wc - zen.hw)).max() * 1e4:.3f} A, high edge "
    f"{np.abs(refs.wave_hig - (zen.wc + zen.hw)).max() * 1e4:.3f} A; Zenodo widths "
    f"{2 * zen.hw.min() * 1e4:.3f}-{2 * zen.hw.max() * 1e4:.3f} A"
)
gaps = (zen.wc - zen.hw).to_numpy()[1:] - (zen.wc + zen.hw).to_numpy()[:-1]
say(
    f"Zenodo bins: gaps between neighbours, excluding the detector gap: max |gap| "
    f"{np.abs(np.delete(gaps, np.argmax(gaps))).max() * 1e4:.4f} A"
)

for det in ("nrs1", "nrs2"):
    say(f"\n== {det} ==")
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    edges_pub = prod[["wave_low", "wave_hi"]].to_numpy()
    lc = fl.load(det)
    say(
        f"bins {len(prod)}; our Stage 4 edges equal bins_pub.txt to "
        f"{np.abs(np.column_stack([lc['wave_low'], lc['wave_hi']]) - edges_pub).max() * 1e4:.4f} A"
    )
    w = prod.wave.to_numpy()
    s = fl.bar(w, prod.d.to_numpy(), prod.e.to_numpy(), dp, ep)
    line("production (emcee) vs Sing", s)
    # Shape of the difference: blocks, ends removed
    diff = s["diff"]
    sig = np.hypot(prod.e, ep).to_numpy()
    edges = np.linspace(w.min(), w.max() + 1e-9, 7)
    blocks = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (w >= a) & (w < b)
        blocks.append(f"{a:.2f}-{b:.2f} {np.average(diff[m], weights=1 / sig[m] ** 2):+.0f}")
    say("weighted mean of ours - offset - theirs in sixths of the band (um, ppm): " + "; ".join(blocks))
    n = len(w)
    for tag, m in (
        ("without the bluest sixth", w >= edges[1]),
        ("without the reddest sixth", w < edges[-2]),
        ("middle two thirds", (w >= edges[1]) & (w < edges[-2])),
    ):
        line(f"  {tag} ({m.sum()} of {n})", fl.bar(w[m], prod.d.to_numpy()[m], prod.e.to_numpy()[m], dp[m], ep[m]))
    # Against 1/flux: a constant additive flux difference (background, 1/f) moves depth by about -depth * df / F
    medflux = np.nanmedian(lc["flux"], axis=1)
    x = 1 / medflux
    x = x / x.mean()
    cf = np.polyfit(x - x.mean(), diff, 1, w=1 / sig)
    rr = diff - np.polyval(cf, x - x.mean())
    sx = fl.bar(w, prod.d.to_numpy() - np.polyval(cf, x - x.mean()), prod.e.to_numpy(), dp, ep)
    say(
        f"flux: median counts blue {medflux[0]:.3g} red {medflux[-1]:.3g}; corr(1/flux, wavelength) "
        f"{np.corrcoef(x, w)[0, 1]:+.3f}; diff = {cf[0]:+.1f} ppm per unit of 1/flux (mean 1); "
        f"rms before {np.std(diff):.1f} after {np.std(rr):.1f}; slope after removing it {sx['slope']:+.1f} "
        f"({sx['n_sigma']:.2f})"
    )
    sky = np.nanmedian(lc["sky"], axis=1)
    say(
        f"Stage 4 sky level per bin (median over time) blue {sky[0]:.3g} red {sky[-1]:.3g}, sky/flux "
        f"{np.median(sky / medflux):.2e}"
    )
    # Least-squares base refit: production orbit, Stage 4 LD, c0 + c1, production clip
    keep = fl.keep_mask(len(lc["t"]))
    base = fl.run_case(det, lc["ld_quad"], fl.OURS[det], keep, lc=lc)
    base["wave"] = w
    base.to_csv(fl.LOGS / f"case_base_{det}.csv", index=False)
    d1 = base.d - prod.d
    d2 = base.rp - prod.rp_lsq
    say(
        f"base lsq minus production emcee median: mean {d1.mean():+.2f} ppm, rms {np.sqrt(np.mean(d1**2)):.2f} ppm, "
        f"max {d1.abs().max():.2f}, rms/err {np.sqrt(np.mean((d1 / prod.e) ** 2)):.3f}; rp minus production lsq: "
        f"rms {np.sqrt(np.mean(d2**2)) * 2 * 0.144 * 1e6:.2f} ppm in depth"
    )
    line("base lsq (production errors held) vs Sing", fl.bar(w, base.d.to_numpy(), prod.e.to_numpy(), dp, ep))
    say(f"median lsq rp error / production error (depth): {np.median(2 * base.rp * base.rp_err * 1e6 / prod.e):.3f}")
    say("Stage 4 LD u1,u2 first/last:", np.round(lc["ld_quad"][[0, -1]], 4).tolist())
out.close()
