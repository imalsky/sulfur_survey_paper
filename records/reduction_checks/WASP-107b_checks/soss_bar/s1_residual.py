"""Step 1: production ours minus published per bin, and the shape of the residual (offset, slope, curvature,
scatter). Writes logs/s1_residual.csv and logs/s1_residual.log."""

import numpy as np
import pandas as pd

import fitlib as F

HERE = F.Path(__file__).resolve().parent
rows, lines = [], []
for det in ("order1", "order2"):
    p = F.production(det)
    p = p[F.in_band(det, p.wave_low.to_numpy(), p.wave_hig.to_numpy())].reset_index(drop=True)
    dp, ep = F.reference(det, p.wave_low, p.wave_hig)
    b = F.bar(p.wave.to_numpy(), p.d.to_numpy(), p.e.to_numpy(), dp, ep)
    lines.append(f"{det} production: {F.fmt(b)}")
    sig = np.hypot(p.e, ep)
    x = p.wave.to_numpy() - p.wave.mean()
    raw = p.d.to_numpy() - dp
    for deg in (0, 1, 2, 3):
        c = np.polyfit(x, raw, deg, w=1 / sig)
        r = (raw - np.polyval(c, x)) / sig
        lines.append(
            f"  poly deg {deg}: med|r| {np.median(abs(r)):.2f} >2sig {np.mean(abs(r) > 2):.2f} "
            f"chi2/dof {np.sum(r**2) / (len(r) - deg - 1):.2f}"
        )
    # scale-factor model: ours = a + s * published
    A = np.column_stack([np.ones_like(dp), dp])
    cs = np.linalg.lstsq(A / sig.to_numpy()[:, None], raw / sig + dp / sig, rcond=None)[0]
    r = (p.d - (cs[0] + cs[1] * dp)) / sig
    lines.append(f"  ours = a + s*pub: s {cs[1]:.4f}, med|r| {np.median(abs(r)):.2f} >2sig {np.mean(abs(r) > 2):.2f}")
    # neighbour correlation of the residual
    rr = b["resid"]
    lines.append(
        f"  lag-1 autocorrelation of resid {np.corrcoef(rr[:-1], rr[1:])[0, 1]:.2f}; "
        f"std of diff/sigma {np.std(rr):.2f}; std of (ours-pub) {np.std(b['diff']):.1f} ppm, "
        f"median sigma {np.median(sig):.1f} ppm, median e_ours {np.median(p.e):.1f}, e_pub {np.median(ep):.1f}"
    )
    # residual against scatter_mult
    lines.append(f"  corr(|resid|, scatter_mult) {np.corrcoef(abs(rr), p.scatter_mult)[0, 1]:.2f}")
    for i in range(len(p)):
        rows.append(
            {
                "det": det,
                "ch": int(p.ch[i]),
                "wave": p.wave[i],
                "d_ours": p.d[i],
                "e_ours": p.e[i],
                "d_pub": dp[i],
                "e_pub": ep[i],
                "diff_after_offset": b["diff"][i],
                "resid": rr[i],
                "scatter_mult": p.scatter_mult[i],
            }
        )
pd.DataFrame(rows).to_csv(HERE / "logs/s1_residual.csv", index=False, float_format="%.6g")
(HERE / "logs/s1_residual.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
