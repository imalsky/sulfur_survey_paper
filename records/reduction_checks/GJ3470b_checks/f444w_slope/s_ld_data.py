"""F444W copy of the F322W2 trace script. Which limb darkening our light curves prefer, and does the remainder follow column flux rather than wavelength.

- chi-square of the fixed-LD fits (ours, theirs), each channel's chi2 divided by its base chi2/dof (the scatter
  multiplier's role), summed; and the free-LD fits' u1+u2 against both fixed sets.
- the remainder after their LD regressed on wavelength and on the bin's median flux (a non-linearity signature).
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
    f"sum over 72 channels of chi2(their LD) - chi2(our LD), scaled: {dchi.sum():+.1f} "
    f"(positive: our light curves prefer our LD); channels preferring theirs: {(dchi < 0).sum()}"
)
for k in range(0, 72, 18):
    print(f"  ch {k}-{k + 17} ({wave[k]:.2f}-{wave[k + 17]:.2f} um): {dchi[k : k + 18].sum():+.1f}")
for n in ("orbit_table2", "pegasus_but_trim", "eureka_but_sys", "ld_free", "pegasus_all"):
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
    coef, cov = np.polyfit(x, dsum, 1, cov=True)
    print(
        f"free u1+u2 minus {lab}: mean {dsum.mean():+.3f} (median {np.median(dsum):+.3f}), trend "
        f"{coef[0]:+.4f} +- {np.sqrt(cov[0, 0]):.4f} per um"
    )
q1f = c["q1_free_our_q2"].q1.to_numpy()
for lab, ref in (("ours", F.u_to_q(u_ours)[:, 0]), ("theirs", F.their_ld_file()[:, 0])):
    coef, cov = np.polyfit(x, q1f - ref, 1, cov=True)
    print(
        f"free q1 (our q2) minus {lab} q1: mean {np.mean(q1f - ref):+.4f}, trend {coef[0]:+.4f} +- "
        f"{np.sqrt(cov[0, 0]):.4f} per um"
    )

rem = F.bar_slope(wave, c["ld_theirs"].d.to_numpy(), e_prod, d_pub, e_pub)["diff"]
flux = np.nanmedian(lc["flux"], axis=1)
fl = (flux - flux.mean()) / flux.std()
wl = (wave - wave.mean()) / wave.std()
for lab, reg in (("wavelength", wl), ("median flux", fl)):
    A = np.c_[np.ones(72), reg]
    w = 1 / sig
    coef, *_ = np.linalg.lstsq(A * w[:, None], rem * w, rcond=None)
    chi2 = np.sum(((rem - A @ coef) / sig) ** 2) / 70
    print(f"remainder (after their LD) on {lab}: {coef[1]:+.1f} ppm per std, chi2/dof {chi2:.4f}")
print(
    f"correlation of wavelength and median flux over the bins: {np.corrcoef(wave, flux)[0, 1]:+.2f}; flux peaks "
    f"at {wave[np.argmax(flux)]:.2f} um"
)
