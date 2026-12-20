"""Which limb darkening our light curves prefer (after the GJ 3470b s_ld_data.py), and the remainder.

- chi-square of the fixed-LD fits (ours, theirs), each channel's chi2 divided by its base chi2/dof (the scatter
  multiplier's role), summed; and the free-LD fits' u1+u2 and q2 against both fixed sets.
- the remainder after their whole recipe regressed on wavelength and on the bin's median flux.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
lc = F.load()
prod = F.production()
_, d_pub, e_pub = F.reference()
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
sig = np.hypot(e_prod, e_pub)
c = {n: pd.read_csv(OUT / f"case_{n}.csv") for n in ("base", "ld_theirs", "ld_free", "q1_free_our_q2")}
scale = c["base"].chi2 / (c["base"].n - 3)
dchi = (c["ld_theirs"].chi2 - c["base"].chi2) / scale
print(
    f"sum over 100 channels of chi2(their LD) - chi2(our LD), scaled: {dchi.sum():+.1f} "
    f"(positive: our light curves prefer our LD); channels preferring theirs: {(dchi < 0).sum()}"
)
for k in range(0, 100, 25):
    print(f"  ch {k}-{k + 24} ({wave[k]:.2f}-{wave[k + 24]:.2f} um): {dchi[k : k + 25].sum():+.1f}")
for n in ("orbit_theirs", "sys_quad", "sys_ypos_ywidth", "ld_free"):
    cc = pd.read_csv(OUT / f"case_{n}.csv")
    same = bool((cc.n == c["base"].n).all())
    print(
        f"  {n}: summed scaled chi2 minus base {((cc.chi2 - c['base'].chi2) / scale).sum():+.1f}"
        f"{'' if same else ' (different points: not comparable)'}"
    )
uf = F.q_to_u(c["ld_free"][["q1", "q2"]].to_numpy())
u_ours = lc["ld_quad"]
u_th = F.q_to_u(F.their_ld_file())
x = wave - wave.mean()
for lab, ref in (("ours", u_ours), ("theirs", u_th)):
    dsum = uf.sum(1) - ref.sum(1)
    p = np.polyfit(x, dsum, 1)
    print(
        f"free u1+u2 minus {lab}: median {np.median(dsum):+.4f}, mean {dsum.mean():+.4f} +- "
        f"{dsum.std(ddof=1) / np.sqrt(len(dsum)):.4f}; trend {p[0]:+.4f} per um"
    )
q_ours, q_th = F.u_to_q(u_ours), F.u_to_q(u_th)
qf = c["ld_free"][["q1", "q2"]].to_numpy()
for lab, ref in (("ours", q_ours), ("theirs", q_th)):
    d1 = c["q1_free_our_q2"].q1.to_numpy() - ref[:, 0]
    print(
        f"q1 free (our q2) minus {lab} q1: median {np.median(d1):+.4f}, mean {d1.mean():+.4f} +- "
        f"{d1.std(ddof=1) / np.sqrt(len(d1)):.4f}; trend {np.polyfit(x, d1, 1)[0]:+.4f} per um"
    )
print(
    f"free q2 median {np.median(qf[:, 1]):.3f} (ours {np.median(q_ours[:, 1]):.3f}, theirs "
    f"{np.median(q_th[:, 1]):.3f}); free q1 median {np.median(qf[:, 0]):.4f} (ours {np.median(q_ours[:, 0]):.4f}, "
    f"theirs {np.median(q_th[:, 0]):.4f})"
)

e = pd.read_csv(OUT / "case_eureka_all.csv")
s = F.bar_slope(wave, e.d.to_numpy(), e_prod, d_pub, e_pub)
flux = np.nanmedian(lc["flux"], axis=1)
for lab, xx in (("wavelength", wave), ("median bin flux", flux)):
    xc = xx - xx.mean()
    coef = np.polyfit(xc, s["diff"], 1, w=1 / sig)
    chi = np.sum(((s["diff"] - np.polyval(coef, xc)) / sig) ** 2) / (len(xc) - 2)
    print(f"remainder after their recipe against {lab}: chi2/dof {chi:.4f}")
