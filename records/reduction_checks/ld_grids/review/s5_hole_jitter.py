"""Item 3: the 10.02-20 um hole of the MPS/Kurucz wavelength grid in MIRI LRS, and row jitter on fine published bins."""

import numpy as np
import pandas as pd
import rv

# A. MIRI LRS 5-12 um, 0.25 um bins: MPS1 nearest and Stagger coefficients; depth effect of the hole past 10.02 um
edges = np.arange(5.0, 12.0 + 1e-9, 0.25)
CASES = [
    ("WASP-39 b", (2783, 1), (0.0, 5500, 4.5), (0.0, 5500, 4.5)),
    ("WASP-80 b", (1177, 1), (0.0, 4500, 4.5), (-0.15, 4100, 4.7)),
    ("HAT-P-12 b", (1281, 1), (0.0, 4500, 4.5), (-0.3, 4600, 4.6)),
]
# every MPS1, MPS2 and Kurucz file on disk shares one wavelength column (so the 10.02-20 um hole is in all of them)
w0 = np.loadtxt(rv.node_path("mps1", -0.15, 4100, 4.7), skiprows=2, usecols=0)
nfile, worst = 0, 0.0
for grid in ("mps1", "mps2", "kurucz"):
    for f in sorted((rv.DATA / grid).rglob("*_spectra.dat")):
        w = np.loadtxt(f, skiprows=2, usecols=0)
        assert len(w) == len(w0), f
        worst = max(worst, float(np.max(np.abs(w / w0 - 1))))
        nfile += 1
print(
    f"{nfile} MPS1/MPS2/Kurucz files: largest relative difference of the wavelength column "
    f"from the first file {worst:.1e}; "
    f"rows between 10.03 and 19.99 um: {int(np.sum((w0 > 100300) & (w0 < 199900)))}"
)

for pname, (prog, obs), sn, mn in CASES:
    st = rv.star(pname)
    fit = rv.Fit(st, rv.window_visits(pname, prog, obs))
    ss, sm = rv.sld("stagger", *sn), rv.sld("mps1", *mn)
    us = np.array([rv.quad(ss, a, b, "JWST_MIRI_LRS") for a, b in zip(edges[:-1], edges[1:])])
    um = np.array([rv.quad(sm, a, b, "JWST_MIRI_LRS") for a, b in zip(edges[:-1], edges[1:])])
    k10 = np.searchsorted(edges, 10.0)  # first bin past 10 um
    print(f"\n{pname} MIRI LRS: depth {st['rp'] ** 2 * 1e6:.0f} ppm")
    for k in (k10 - 2, k10 - 1, k10, k10 + 1, k10 + 3, len(edges) - 2):
        print(f"  bin {edges[k]:.2f}-{edges[k + 1]:.2f}: stagger u {us[k].round(4)}  mps1 u {um[k].round(4)}")
    # effect of freezing the profile at 10 um, measured inside Stagger (which has rows there):
    # Stagger's 9.75-10.0 coefficients used for each 10-12 um bin, against Stagger's own coefficients of that bin
    frozen = np.array([fit.bias(us[k], us[k10 - 1]) for k in range(k10, len(edges) - 1)])
    print(f"  Stagger frozen at its 9.75-10.0 um bin vs Stagger's own, bins 10-12 um: bias {frozen.round(1)} ppm")
    d = np.array([fit.bias(us[k], um[k]) for k in range(len(edges) - 1)])
    print(f"  mps1 nearest vs stagger per bin, 5-12 um: {d.round(1)}")

# B. fine published bins: MPS has 0-1 rows per bin
cw_ct = None


def g395h_throughput():
    """G395H throughput table with a polynomial blue extension."""
    d = np.loadtxt(rv.DATA / "Sensitivity_files/JWST_NIRSpec_G395H_throughput.csv", skiprows=1, delimiter=",")
    w, t = d[:, 0], d[:, 1]
    use = (w > 32000) | (w < 30000)
    poly = np.polyfit(w[use], t[use], 7)
    wp = np.linspace(2.733e4, w[0], 10000)
    tp = np.polyval(poly, wp) - 0.015
    tp[tp < 0] = 0
    return np.append(wp, w), np.append(tp, t)


cw, ct = g395h_throughput()
m = pd.read_csv(rv.PAPER / "data/inhouse_reductions/manifest.csv")


def win(planet, prog, obs):
    """Start and end of a visit in hours from mid-transit, from the manifest."""
    r = m[(m.planet == planet) & (m.program == prog) & (m.obs == obs)].iloc[0]
    dur = (r.visit_end_mjd_utc - r.visit_start_mjd_utc) * 24
    off = float(r.transit_centre_minus_visit_mid_h)
    return -off - dur / 2, -off + dur / 2


FINE = [
    (
        "HAT-P-26b",
        "HAT-P-26 b",
        (1312, 3),
        ["HAT-P-26b/G395H_NRS1.csv", "HAT-P-26b/G395H_NRS2.csv"],
        "custom",
        (0.0, 5000, 4.5),
        (-0.05, 5100, 4.6),
    ),
    (
        "WASP-166b",
        "WASP-166 b",
        (2062, 3),
        ["WASP-166b/G395M_0p018um.csv"],
        "JWST_NIRSpec_G395M",
        (0.0, 6000, 4.5),
        (0.2, 6000, 4.3),
    ),
]
for planet, pname, (prog, obs), files, mode, sn, mn in FINE:
    st = rv.star(pname)
    fit = rv.Fit(st, win(planet, prog, obs))
    ss, sm = rv.sld("stagger", *sn), rv.sld("mps1", *mn)
    for f in files:
        d = pd.read_csv(rv.PAPER / "records/published_spectra/pass_bar_references" / f)
        d = (
            d[d.wave_low >= 2.87] if mode != "custom" else d
        )  # G395M throughput starts at 2.87 um; Eureka extends only G395H
        lo, hi = d.wave_low.to_numpy(), d.wave_hig.to_numpy()
        e_pub = 2 * d["rp/rs"].to_numpy() * 0.5 * (d["rp/rs_err_low"].to_numpy() + d["rp/rs_err_hih"].to_numpy()) * 1e6
        kw = dict(cw=cw, ct=ct) if mode == "custom" else {}
        us = np.array([rv.quad(ss, a, b, mode, **kw) for a, b in zip(lo, hi)])
        um = np.array([rv.quad(sm, a, b, mode, **kw) for a, b in zip(lo, hi)])
        b = np.array([fit.bias(s_, m_) for s_, m_ in zip(us, um)])
        sh = b - b.mean()
        # smooth part: cubic in wavelength; jitter = what is left
        x = 0.5 * (lo + hi)
        jit = sh - np.polyval(np.polyfit(x, sh, 3), x)
        nun = len(np.unique(np.round(um[:, 0], 9)))
        sig = np.sqrt(2) * e_pub
        print(
            f"\n{planet} {f}: {len(lo)} bins {lo[0]:.3f}-{hi[-1]:.3f} um, "
            f"median width {np.median(hi - lo):.4f}; distinct MPS1 u1 values {nun}; "
            f"mps1 minus stagger depth: mean {b.mean():+.1f}, shape rms {sh.std():.1f}, max {np.abs(sh).max():.1f}, "
            f"jitter about a cubic rms {jit.std():.1f} max {np.abs(jit).max():.1f} ppm; "
            f"published err median {np.median(e_pub):.0f} ppm; "
            f"max |shape|/(sqrt2 pub err) {np.abs(sh / sig).max():.3f}, rms {np.std(sh / sig):.3f}"
        )
