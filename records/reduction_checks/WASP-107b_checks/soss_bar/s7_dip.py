"""Step 2e: the second-contact dip and the third-contact bump (notes.md "SOSS white-light screen: WASP-107b"), on
case B (integration 443 removed). Both are kept by Krishnamurthy et al. and by us; this masks them to measure
their part. Windows: 12 min from BMJD 60106.95943 - 2 min (the dip, about 8 min) and the 12 min ending at third
contact of our order-1 orbit (the bump). Fixed and free limb darkening. Also the bar on the bins the published
zeroth-order masks cover in part. Writes logs/s7_dip.log."""

import numpy as np

import fitlib as F

HERE = F.Path(__file__).resolve().parent
DIP0 = 60106.95943 - 2 / 1440
lines = []
for det in ("order1", "order2"):
    lc = F.load(det)
    t = lc["t"]
    o = F.orbit_ours(det)
    b = o["a"] * np.cos(np.radians(o["inc"]))
    rp = 0.1438
    half_t23 = F.PER / np.pi * np.arcsin(np.sqrt((1 - rp) ** 2 - b**2) / o["a"]) / 2
    t3 = o["t0"] + half_t23
    dip = np.flatnonzero((t >= DIP0) & (t <= DIP0 + 12 / 1440))
    bump = np.flatnonzero((t >= t3 - 12 / 1440) & (t <= t3))
    lines.append(
        f"{det}: second contact {o['t0'] - half_t23:.5f}, third {t3:.5f}; dip ints {dip.min()}-{dip.max()}, "
        f"bump ints {bump.min()}-{bump.max()}"
    )
    p = F.production(det)
    p = p[F.in_band(det, p.wave_low.to_numpy(), p.wave_hig.to_numpy())].reset_index(drop=True)
    dp, ep = F.reference(det, p.wave_low, p.wave_hig)
    wave = p.wave.to_numpy()
    for ld in ("fixed", "free"):
        for name, drop in (("B", [443]), ("B, dip and bump masked", [443, *dip, *bump])):
            d, e = [], []
            for ch in p.ch:
                v = F.Fitter(lc, ch, lc["ld_quad"][ch], o, drop=drop).fit(fit_ld=(ld == "free"))
                d.append(v["rp"] ** 2 * 1e6)
                e.append(2 * v["rp"] * v["rp_err"] * 1e6)
            d, e = np.array(d), np.array(e)
            bb = F.bar(wave, d, e, dp, ep)
            lines.append(f"  LD {ld:5s} {name:23s} (lsq errors): {F.fmt(bb)}")
            if det == "order1" and name == "B" and ld == "fixed":
                part = [
                    i
                    for i in range(len(p))
                    if any(
                        p.wave_low[i] < hi and p.wave_hig[i] > lo
                        for lo, hi in ((0.935, 0.945), (1.098, 1.112), (1.775, 1.785), (1.834, 1.844))
                    )
                ]
                lines.append(
                    "    bins the zeroth-order masks cover in part (um, resid): "
                    + ", ".join(f"{wave[i]:.4f} {bb['resid'][i]:+.2f}" for i in part)
                )
(HERE / "logs/s7_dip.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
