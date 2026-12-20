"""Step 2b: their method against ours, on the light curves without integration 443 (case B of s2_int443.py).
Krishnamurthy et al. 2026 sec. 2.2 and Table 1: T0 and b per order from the broadband fit, fixed in the
spectroscopic fits; quadratic limb darkening fitted per light curve; no detrending (c0 only). Each switch alone,
then all together. Pass bar with the production errors held (and with the least-squares errors for the full set).
Writes logs/s3_method.csv and logs/s3_method.log."""

import numpy as np
import pandas as pd

import fitlib as F

HERE = F.Path(__file__).resolve().parent
DROP = [443]
CASES = {
    "B ours (443 removed)": dict(orbit="ours", ld="fixed", slope=True),
    "their orbit (Table 1)": dict(orbit="theirs", ld="fixed", slope=True),
    "no c1 (no detrending)": dict(orbit="ours", ld="fixed", slope=False),
    "LD free (q1, q2 uniform)": dict(orbit="ours", ld="free", slope=True),
    "all three (their method)": dict(orbit="theirs", ld="free", slope=False),
    "their orbit + no c1": dict(orbit="theirs", ld="fixed", slope=False),
}
lines, rows = [], []
for det in ("order1", "order2"):
    lc = F.load(det)
    p = F.production(det)
    p = p[F.in_band(det, p.wave_low.to_numpy(), p.wave_hig.to_numpy())].reset_index(drop=True)
    dp, ep = F.reference(det, p.wave_low, p.wave_hig)
    wave = p.wave.to_numpy()
    ot = F.orbit_theirs(det)
    lines.append(
        f"{det}: their orbit a/R* {ot['a']:.3f} inc {ot['inc']:.3f} t0 {ot['t0']:.6f}; "
        f"ours a/R* {F.orbit_ours(det)['a']:.3f} inc {F.orbit_ours(det)['inc']:.3f} t0 {F.orbit_ours(det)['t0']:.6f}"
    )
    base = None
    for name, c in CASES.items():
        orb = ot if c["orbit"] == "theirs" else F.orbit_ours(det)
        d, e, u1 = [], [], []
        for ch in p.ch:
            f = F.Fitter(lc, ch, lc["ld_quad"][ch], orb, drop=DROP, slope=c["slope"])
            v = f.fit(fit_ld=(c["ld"] == "free"))
            d.append(v["rp"] ** 2 * 1e6)
            e.append(2 * v["rp"] * v["rp_err"] * 1e6)
            u1.append(v.get("u1", lc["ld_quad"][ch][0]))
        d, e = np.array(d), np.array(e)
        if base is None:
            base = d
        b = F.bar(wave, d, p.e.to_numpy(), dp, ep)
        x = wave - wave.mean()
        dslope = np.polyfit(x, d - base, 1, w=1 / np.hypot(p.e, ep))[0]
        lines.append(
            f"  {name:26s}: {F.fmt(b)}  | vs B: mean {np.mean(d - base):+6.1f} ppm, slope {dslope:+7.1f} ppm/um"
        )
        if c["ld"] == "free":
            lines.append(
                f"  {'':26s}  lsq errors: {F.fmt(F.bar(wave, d, e, dp, ep))}; median e_lsq/e_prod "
                f"{np.median(e / p.e):.2f}"
            )
        for i in range(len(p)):
            rows.append(
                {
                    "det": det,
                    "case": name,
                    "wave": wave[i],
                    "d": d[i],
                    "e_lsq": e[i],
                    "u1": u1[i],
                    "d_pub": dp[i],
                    "e_pub": ep[i],
                    "e_prod": p.e[i],
                }
            )
pd.DataFrame(rows).to_csv(HERE / "logs/s3_method.csv", index=False, float_format="%.6g")
(HERE / "logs/s3_method.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
