"""Step 4: the limb-darkening lever in detail.

1. Free q1, q2 in our white light per detector (as their white-light pass) against the same fit of their record (s1).
2. Free q per channel (case_ld_free): block means against the model sets; their iterative procedure on our data
   (mean q offset of the free fits from Stagger, per detector, then a fixed refit).
3. Slope against offsets added to Stagger q1, q2 (both mu_min), per detector, with chi-square of our data; the offset
   pair that zeroes each detector's slope; Sing et al.'s pair (-0.0378, +0.175) for comparison.
4. Their offsets read as offsets in u1, u2 instead of q1, q2.

usage: s4_ld_offsets.py   (writes logs/s4_ld_offsets.log, logs/s4_offset_grid.csv)
"""

import sys
from pathlib import Path

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

ld = pd.read_csv(fl.LOGS / "ld_coeffs.csv")
log = open(fl.LOGS / "s4_ld_offsets.log", "w")
DQ1 = np.round(np.arange(-0.07, 0.0301, 0.01), 3)
DQ2 = np.round(np.arange(-0.05, 0.2501, 0.05), 3)


def say(*a):
    """Print to the terminal and the log."""
    print(*a)
    print(*a, file=log)


def stats(det, res, prod, dp, ep):
    """Bar statistics of a refit with production errors held."""
    return fl.bar(prod.wave.to_numpy(), res.d.to_numpy(), prod.e.to_numpy(), dp, ep)


grid_rows = []
for det in ("nrs1", "nrs2"):
    say(f"\n== {det} ==")
    lc = fl.load(det)
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    s = ld[ld.det == det].reset_index(drop=True)
    w = s.wave.to_numpy()
    # 1. white light, free q
    t, f, e = lc["t"], lc["white"], lc["white_err"]
    keep = fl.keep_mask(len(t)) & np.isfinite(f)
    tl = t - t[keep].mean()
    p = batman.TransitParams()
    o = fl.OURS[det]
    p.per, p.ecc, p.w, p.limb_dark, p.u, p.rp = fl.PER, 0.0, 90.0, "quadratic", [0.1, 0.2], 0.144
    p.t0, p.a, p.inc = o["t0"], o["a"], o["inc"]
    m = batman.TransitModel(p, t)
    med = np.nanmedian(f[keep])

    def resid(x):
        """Normalised white-light residuals."""
        p.t0, p.a, p.inc, p.rp = x[:4]
        p.u = list(fl.q_to_u(np.array(x[4:6])))
        return ((f / med - m.light_curve(p) * (x[6] + x[7] * tl)) / (e / med))[keep]

    x = least_squares(
        resid,
        [o["t0"], o["a"], o["inc"], 0.144, 0.1, 0.2, 1, 0],
        bounds=([o["t0"] - 0.01, 10, 85, 0.1, 0, 0, 0.9, -1], [o["t0"] + 0.01, 30, 90, 0.2, 1, 1, 1.1, 1]),
        x_scale="jac",
        xtol=1e-12,
        ftol=1e-12,
    ).x
    qw = fl.u_to_q(lc["ld_white"])
    say(
        f"our white light, orbit and q free: a/R* {x[1]:.3f} inc {x[2]:.3f} q1 {x[4]:.3f} q2 {x[5]:.3f} "
        f"(our Stage 4 white MPS-ATLAS q1 {qw[0]:.3f} q2 {qw[1]:.3f}; their record's fit: see s1_their_orbit.log)"
    )
    # 2. free q per channel, block means
    free = pd.read_csv(fl.LOGS / f"case_ld_free_{det}.csv")
    edges = np.linspace(w.min(), w.max() + 1e-9, 5)
    for a, b in zip(edges[:-1], edges[1:]):
        k = (w >= a) & (w < b)
        say(
            f"  {a:.2f}-{b:.2f} um: free q1 {np.median(free.q1[k]):.3f} q2 {np.median(free.q2[k]):.3f} | "
            + " ".join(
                f"{n} {s[f'{n}_q1'][k].mean():.3f},{s[f'{n}_q2'][k].mean():.3f}"
                for n in ("mps1_prod", "stagger_mu01", "stagger_mu00", "sing_mu01", "sing_mu00")
            )
        )
    for mu in ("01", "00"):
        qs = s[[f"stagger_mu{mu}_q1", f"stagger_mu{mu}_q2"]].to_numpy()
        off = np.median(free[["q1", "q2"]].to_numpy() - qs, axis=0)
        u = fl.q_to_u(np.clip(qs + off, 0, 1))
        res = fl.run_case(det, u, fl.OURS[det], fl.keep_mask(len(t)), lc=lc)
        st = stats(det, res, prod, dp, ep)
        say(
            f"their procedure on our data, Stagger mu_min 0.{mu[1]}: median offset dq1 {off[0]:+.4f} "
            f"dq2 {off[1]:+.4f}; "
            f"fixed refit slope {st['slope']:+.1f} ({st['n_sigma']:.2f}), offset {st['offset']:+.1f}, "
            f"med {st['med_abs']:.3f}, chi2 {res.chi2.sum():.1f}"
        )
    # 3. offset grid on Stagger
    for mu in ("01", "00"):
        qs = s[[f"stagger_mu{mu}_q1", f"stagger_mu{mu}_q2"]].to_numpy()
        for d1 in DQ1:
            for d2 in DQ2:
                q = qs + np.array([d1, d2])
                if (q < 0).any() or (q > 1).any():
                    continue
                res = fl.run_case(det, fl.q_to_u(q), fl.OURS[det], fl.keep_mask(len(t)), lc=lc)
                st = stats(det, res, prod, dp, ep)
                grid_rows.append(
                    {
                        "det": det,
                        "mu_min": float(f"0.{mu[1]}"),
                        "dq1": d1,
                        "dq2": d2,
                        "slope": st["slope"],
                        "n_sigma": st["n_sigma"],
                        "offset": st["offset"],
                        "med_abs": st["med_abs"],
                        "chi2": res.chi2.sum(),
                    }
                )
    # 4. their offsets in u
    for mu in ("01", "00"):
        u = s[[f"stagger_mu{mu}_u1", f"stagger_mu{mu}_u2"]].to_numpy() + np.array(fl.Q_OFFSET_SING)
        res = fl.run_case(det, u, fl.OURS[det], fl.keep_mask(len(t)), lc=lc)
        st = stats(det, res, prod, dp, ep)
        say(
            f"Stagger mu_min 0.{mu[1]} + their offsets read as du1, du2: slope {st['slope']:+.1f} "
            f"({st['n_sigma']:.2f}),"
            f" offset {st['offset']:+.1f}, chi2 {res.chi2.sum():.1f}"
        )
g = pd.DataFrame(grid_rows)
g.to_csv(fl.LOGS / "s4_offset_grid.csv", index=False)
say("\nOffset grid on Stagger: slope (ppm/um) by dq1 (rows) and dq2 (columns)")
for (det, mu), sub in g.groupby(["det", "mu_min"]):
    say(f"{det} mu_min {mu}:")
    say(sub.pivot(index="dq1", columns="dq2", values="slope").round(0).to_string())
    best = sub.loc[sub.chi2.idxmin()]
    say(f"  lowest chi2 at dq1 {best.dq1:+.2f} dq2 {best.dq2:+.2f} (slope {best.slope:+.1f})")
log.close()
