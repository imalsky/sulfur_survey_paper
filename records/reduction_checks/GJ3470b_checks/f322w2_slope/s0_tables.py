"""Step 0: the reference against Table 3, the -163 ppm offset, the production bar, where the slope sits, and the two
limb-darkening sets. Writes logs/s0_tables.log (stdout) and logs/s0_bins.csv.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
RAW = f"{F.PAPER}/records/published_spectra/raw/beatty24_GJ3470b"


def mrt(name):
    rows = []
    for line in open(f"{RAW}/{name}"):
        p = line.split()
        if len(p) == 4 and p[0][0].isdigit() and "." in p[0]:
            try:
                rows.append([float(p[0]), float(p[1]), float(p[2]), float(p[3])])
            except ValueError:
                pass
    return np.array(rows)


t3, t4 = mrt("apjlad55e9t3_mrt.txt"), mrt("apjlad55e9t4_mrt.txt")
z, d_pub, e_pub = F.reference()
print("== Q2: reference against Table 3 (MRT)")
print(f"rows: Table 3 {len(t3)}, reference {len(z)}, Table 4 {len(t4)}")
print(
    f"edges: max |low - MRT| {np.max(np.abs(z.wave_low - t3[:, 0])):.2e} um, max |high - MRT| "
    f"{np.max(np.abs(z.wave_hig - t3[:, 1])):.2e} um; widths {np.unique(np.round(t3[:, 1] - t3[:, 0], 4))}"
)
print(
    f"depth: max |ref - MRT| {np.max(np.abs(d_pub - t3[:, 2])):.2e} ppm; error: max |ref - MRT| "
    f"{np.max(np.abs(e_pub - t3[:, 3])):.2e} ppm"
)
ours_edges = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
print(f"our pub bins against Table 3: max edge difference {np.max(np.abs(ours_edges - t3[:, :2])):.2e} um")

print(
    "\n== Q2/Q5: is Table 3 offset by -163 ppm? (note G1 says yes; Appendix B.2 says the depths have not been offset)"
)
w = 1 / t3[:, 3] ** 2
print(
    f"Table 3 weighted mean {np.sum(w * t3[:, 2]) / np.sum(w):.0f} ppm, plain mean {t3[:, 2].mean():.0f}; "
    f"Table 2 broadband F322W2 depth 5999 +- 21 (not offset), Rp/R* 0.07746 -> {0.07746**2 * 1e6:.0f}"
)
ov3 = t3[t3[:, 0] >= 3.889]
ov4 = t4[t4[:, 1] <= 3.951]
print("overlap 3.89-3.95 um, Table 3 rows:", [(r[0], r[2], r[3]) for r in ov3])
print("overlap 3.89-3.95 um, Table 4 rows:", [(r[0], r[2], r[3]) for r in ov4])
m3, m4 = np.mean(ov3[:, 2]), np.mean(ov4[:, 2])
e = np.hypot(np.sqrt(np.sum(ov3[:, 3] ** 2)) / len(ov3), np.sqrt(np.sum(ov4[:, 3] ** 2)) / len(ov4))
print(f"Table 3 minus Table 4 in the overlap: {m3 - m4:+.0f} +- {e:.0f} ppm (B.3: 163 +- 39 before the offset)")

print("\n== Production pass bar (our Stage 5 pub emcee medians)")
prod = F.production()
wave = prod.wave.to_numpy()
s = F.bar_slope(wave, prod.d.to_numpy(), prod.e.to_numpy(), d_pub, e_pub)
print(
    f"slope {s['slope']:+.2f} +- {s['slope_err']:.2f} (scaled {s['slope_err_scaled']:.2f}) = {s['n_sigma']:.2f}; "
    f"offset {s['offset']:+.1f}; median |r| {s['med_abs']:.3f}; chi2/dof about line {s['chi2dof']:.3f}"
)
print(
    f"error ratio median {np.median(prod.e / e_pub):.3f}; with unscaled error the slope reads "
    f"{abs(s['slope']) / s['slope_err']:.2f} errors"
)

print("\n== Q1: where the slope sits")
sig = np.hypot(prod.e.to_numpy(), e_pub)
for lo, hi, lab in (
    (2.45, 3.95, "all"),
    (2.6, 3.95, "without <2.6 um"),
    (2.45, 3.7, "without >3.7 um"),
    (2.6, 3.7, "without both ends"),
    (2.45, 3.2, "blue half 2.45-3.2"),
    (3.2, 3.95, "red half 3.2-3.95"),
    (2.45, 2.6, "2.45-2.6 only"),
    (3.7, 3.95, "3.7-3.95 only"),
):
    m = (wave > lo) & (wave < hi)
    ss = F.bar_slope(wave[m], prod.d.to_numpy()[m], prod.e.to_numpy()[m], d_pub[m], e_pub[m])
    print(
        f"{lab:22s} n {m.sum():3d}: slope {ss['slope']:+7.1f} +- {ss['slope_err_scaled']:5.1f} = "
        f"{ss['n_sigma']:5.2f}; offset {ss['offset']:+6.1f}"
    )
diff = s["diff"]
print("binned residual (ours - offset - published), ppm, in 0.15 um blocks:")
for k in range(10):
    m = slice(10 * k, 10 * k + 10)
    ww = 1 / sig[m] ** 2
    print(
        f"  {wave[m][0]:.3f}-{wave[m][-1]:.3f}: {np.sum(ww * diff[m]) / np.sum(ww):+6.1f} +- "
        f"{1 / np.sqrt(np.sum(ww)):4.1f}"
    )
print("10 largest |resid| bins (sigma = quadrature sum):")
order = np.argsort(-np.abs(s["resid"]))[:10]
for i in order:
    print(
        f"  ch {i:3d} {wave[i]:.4f} um: diff {diff[i]:+6.1f} ppm, resid {s['resid'][i]:+.2f}, ours {prod.d[i]:.0f} "
        f"+- {prod.e[i]:.0f}, published {d_pub[i]:.0f} +- {e_pub[i]:.0f}"
    )

print(
    "\n== Limb darkening (quadratic u): ours (Stage 4 exotic-ld_quad, MPS-ATLAS set 1 at 3600 K, 4.695, +0.2) "
    "and theirs (their ld_file read as Kipping q, as their epf's limb_dark kipping2013 does)"
)
lc = F.load()
q = F.their_ld_file()
u_th = F.q_to_u(q)
u_ours = lc["ld_quad"]
print(" ch  wave   ours u1  u2    sum  | file c1  c2  | theirs u1  u2   sum | sum ours-theirs")
for i in range(0, 100, 5):
    print(
        f"{i:3d} {wave[i]:.3f}  {u_ours[i, 0]:.3f} {u_ours[i, 1]:.3f} {u_ours[i].sum():.3f} | {q[i, 0]:.4f} "
        f"{q[i, 1]:.4f} | {u_th[i, 0]:.4f} {u_th[i, 1]:.4f} {u_th[i].sum():.3f} | {u_ours[i].sum() - u_th[i].sum():+.3f}"
    )
print(
    "their u1 at channels 27, 36, 45, 54, 63, 90 (round if the file is q from tabulated u):",
    np.round(u_th[[27, 36, 45, 54, 63, 90], 0], 6),
)
print(
    f"our u1 jumps between neighbours: largest |du1| {np.max(np.abs(np.diff(u_ours[:, 0]))):.3f}, |du2| "
    f"{np.max(np.abs(np.diff(u_ours[:, 1]))):.3f}"
)
pd.DataFrame(
    {
        "ch": prod.ch,
        "wave": wave,
        "d_ours": prod.d,
        "e_ours": prod.e,
        "d_pub": d_pub,
        "e_pub": e_pub,
        "diff": diff,
        "resid": s["resid"],
        "u1_ours": u_ours[:, 0],
        "u2_ours": u_ours[:, 1],
        "u1_theirs": u_th[:, 0],
        "u2_theirs": u_th[:, 1],
    }
).to_csv(OUT / "s0_bins.csv", index=False)
