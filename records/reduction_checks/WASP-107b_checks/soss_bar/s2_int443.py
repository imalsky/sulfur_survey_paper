"""Step 2a: integration 443 (0.2 h after mid-transit), whose exoTEDRF Stage 3 errors are zero or near zero in most
columns of both orders. Least-squares refits of every compared channel, production model (our orbit, ExoTiC-LD
fixed, c0 + c1, manual_clip [0, 3]):
  A  as production (reproduction check against the emcee medians),
  B  integration 443 removed,
  C  integration 443 kept with its errors raised to the channel median (error floor 0.5 of the median).
Pass bar of each, with (i) the production emcee errors held and (ii) the least-squares errors.
Writes logs/s2_int443.csv and logs/s2_int443.log."""

import numpy as np
import pandas as pd

import fitlib as F

HERE = F.Path(__file__).resolve().parent
BAD = 443
lines, rows = [], []
for det in ("order1", "order2"):
    lc = F.load(det)
    rel = lc["err"][:, BAD] / np.nanmedian(lc["err"], axis=1)
    p = F.production(det)
    keep = F.in_band(det, p.wave_low.to_numpy(), p.wave_hig.to_numpy())
    p = p[keep].reset_index(drop=True)
    dp, ep = F.reference(det, p.wave_low, p.wave_hig)
    orb = F.orbit_ours(det)
    res = {}
    for case, kw in (("A", {}), ("B", {"drop": [BAD]}), ("C", {"err_floor": 0.5})):
        d, e = [], []
        for ch in p.ch:
            v = F.Fitter(lc, ch, lc["ld_quad"][ch], orb, **kw).fit()
            d.append(v["rp"] ** 2 * 1e6)
            e.append(2 * v["rp"] * v["rp_err"] * 1e6)
        res[case] = (np.array(d), np.array(e))
    dA = res["A"][0]
    lines.append(
        f"{det}: integration {BAD} error / channel median error: min {np.nanmin(rel):.2e}, "
        f"median {np.nanmedian(rel):.3f}; channels compared with it below 0.1: {int(np.sum(rel[p.ch] < 0.1))}"
    )
    lines.append(
        f"  A - production depth: median {np.median(dA - p.d):+.1f} ppm, max |.| {np.max(abs(dA - p.d)):.1f} ppm"
    )
    lines.append(f"  production          : {F.fmt(F.bar(p.wave.to_numpy(), p.d.to_numpy(), p.e.to_numpy(), dp, ep))}")
    for case in ("A", "B", "C"):
        d, e = res[case]
        lines.append(f"  {case} prod errors     : {F.fmt(F.bar(p.wave.to_numpy(), d, p.e.to_numpy(), dp, ep))}")
        lines.append(f"  {case} lsq errors      : {F.fmt(F.bar(p.wave.to_numpy(), d, e, dp, ep))}")
    bB = F.bar(p.wave.to_numpy(), res["B"][0], res["B"][1], dp, ep)
    worst = np.argsort(-abs(bB["resid"]))[:6]
    lines.append("  B worst bins (um, resid): " + ", ".join(f"{p.wave[i]:.4f} {bB['resid'][i]:+.2f}" for i in worst))
    lines.append(
        f"  B - production depth on bins where int {BAD} err < 0.1 median: "
        + ", ".join(f"{p.wave[i]:.4f} {res['B'][0][i] - p.d[i]:+.0f}" for i in range(len(p)) if rel[p.ch[i]] < 0.1)
    )
    for i in range(len(p)):
        rows.append(
            {
                "det": det,
                "ch": int(p.ch[i]),
                "wave": p.wave[i],
                "rel_err_int443": rel[p.ch[i]],
                "d_prod": p.d[i],
                "e_prod": p.e[i],
                "d_A": res["A"][0][i],
                "e_A": res["A"][1][i],
                "d_B": res["B"][0][i],
                "e_B": res["B"][1][i],
                "d_C": res["C"][0][i],
                "e_C": res["C"][1][i],
                "d_pub": dp[i],
                "e_pub": ep[i],
            }
        )
pd.DataFrame(rows).to_csv(HERE / "logs/s2_int443.csv", index=False, float_format="%.6g")
(HERE / "logs/s2_int443.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
