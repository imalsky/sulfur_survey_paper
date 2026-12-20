"""Step 0: the reference against the record's table, the production bar, where the slope sits, the two
limb-darkening sets, and the bar against the record's other two reductions (Pegasus, tshirt).
Writes logs/s0_tables.log (stdout) and logs/s0_bins.csv.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
z, d_pub, e_pub = F.reference()
w_e, bw_e, d_e, e_e = F.record_spectrum("eureka")
print("== Q2: reference against the record's NIRCam_F322W2_Fiducial_Eureka_Spectrum.txt")
print(f"rows: record {len(w_e)}, reference {len(z)}; widths (record column, half width) {np.unique(bw_e)}")
print(
    f"centres: max |ref - record| {np.max(np.abs(z.wave - w_e)):.2e} um; edges max |low - (c - hw)| "
    f"{np.max(np.abs(z.wave_low - (w_e - bw_e))):.2e}, |high - (c + hw)| {np.max(np.abs(z.wave_hig - (w_e + bw_e))):.2e}"
)
print(
    f"depth: max |ref - record| {np.max(np.abs(d_pub - d_e)):.3f} ppm (record rounded to 1 ppm); error: max |ref - "
    f"record| {np.max(np.abs(e_pub - e_e)):.3f} ppm"
)
ours_edges = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
print(
    f"our pub bins against the reference: max edge difference "
    f"{np.max(np.abs(ours_edges - z[['wave_low', 'wave_hig']].to_numpy())):.2e} um"
)

print("\n== Production pass bar (our Stage 5 pub emcee medians)")
prod = F.production()
wave, d_o, e_o = prod.wave.to_numpy(), prod.d.to_numpy(), prod.e.to_numpy()
s = F.bar_slope(wave, d_o, e_o, d_pub, e_pub)
print(
    f"slope {s['slope']:+.2f} +- {s['slope_err']:.2f} (scaled {s['slope_err_scaled']:.2f}) = {s['n_sigma']:.2f}; "
    f"offset {s['offset']:+.1f}; median |r| {s['med_abs']:.3f}; chi2/dof about line {s['chi2dof']:.3f}"
)
print(f"error ratio median {np.median(e_o / e_pub):.3f}")

print("\n== Q1: where the slope sits")
sig = np.hypot(e_o, e_pub)
for lo, hi, lab in (
    (2.45, 3.95, "all"),
    (2.6, 3.95, "without <2.6 um"),
    (2.45, 3.8, "without >3.8 um"),
    (2.6, 3.8, "without both ends"),
    (2.45, 3.2, "blue half 2.45-3.2"),
    (3.2, 3.95, "red half 3.2-3.95"),
    (2.45, 2.9, "2.45-2.9"),
    (2.9, 3.95, "2.9-3.95"),
):
    m = (wave > lo) & (wave < hi)
    ss = F.bar_slope(wave[m], d_o[m], e_o[m], d_pub[m], e_pub[m])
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
for i in np.argsort(-np.abs(s["resid"]))[:10]:
    print(
        f"  ch {i:3d} {wave[i]:.4f} um: diff {diff[i]:+6.1f} ppm, resid {s['resid'][i]:+.2f}, ours {d_o[i]:.0f} "
        f"+- {e_o[i]:.0f}, published {d_pub[i]:.0f} +- {e_pub[i]:.0f}"
    )
k = np.argsort(-np.abs(s["resid"]))[:10]
m = np.ones(100, bool)
m[k] = False
ss = F.bar_slope(wave[m], d_o[m], e_o[m], d_pub[m], e_pub[m])
print(f"without those 10: slope {ss['slope']:+.1f} +- {ss['slope_err_scaled']:.1f} = {ss['n_sigma']:.2f}")

print("\n== Against the record's other reductions (their 100 bins, same edges) and between theirs")
others = {n: F.record_spectrum(n) for n in ("pegasus", "tshirt")}
for n, (w_n, bw_n, d_n, e_n) in others.items():
    print(f"{n}: max |centre - reference| {np.max(np.abs(w_n - z.wave)):.4f} um")
    a = F.bar_slope(wave, d_o, e_o, d_n, e_n)
    b = F.bar_slope(wave, d_e, e_e, d_n, e_n)
    print(
        f"  ours vs {n}: slope {a['slope']:+.1f} +- {a['slope_err_scaled']:.1f} = {a['n_sigma']:.2f}, median |r| "
        f"{a['med_abs']:.3f}, frac>2 {a['frac2']:.2f}, err ratio {np.median(e_o / e_n):.2f}"
    )
    print(
        f"  their Eureka! vs {n}: slope {b['slope']:+.1f} +- {b['slope_err_scaled']:.1f} = {b['n_sigma']:.2f}, "
        f"median |r| {b['med_abs']:.3f}, err ratio {np.median(e_e / e_n):.2f}"
    )
w_p, _, d_p, e_p = others["pegasus"]
w_t, _, d_t, e_t = others["tshirt"]
c = F.bar_slope(wave, d_p, e_p, d_t, e_t)
print(f"  Pegasus vs tshirt: slope {c['slope']:+.1f} +- {c['slope_err_scaled']:.1f} = {c['n_sigma']:.2f}")

print(
    "\n== Limb darkening: ours (Stage 4 exotic-ld_quad, MPS-ATLAS set 1 interpolated at 4425 K, 4.633, +0.02) "
    "and theirs (their ld_file read as Kipping q, as their epf's limb_dark kipping2013 does)"
)
lc = F.load()
q = F.their_ld_file()
u_th = F.q_to_u(q)
u_ours = lc["ld_quad"]
print(" ch  wave   ours u1  u2    sum  | file c1  c2  | theirs u1  u2   sum | sum ours-theirs")
for i in list(range(0, 100, 10)) + [99]:
    print(
        f"{i:3d} {wave[i]:.3f}  {u_ours[i, 0]:.3f} {u_ours[i, 1]:.3f} {u_ours[i].sum():.3f} | {q[i, 0]:.4f} "
        f"{q[i, 1]:.4f} | {u_th[i, 0]:.4f} {u_th[i, 1]:.4f} {u_th[i].sum():.3f} | {u_ours[i].sum() - u_th[i].sum():+.3f}"
    )
print("their u1, u2 at every 9th channel (three-decimal values if the file is q made from tabulated u):")
print(np.round(u_th[::9], 6))
print(f"their first rows identical: channels 0-{np.argmax(np.any(q != q[0], axis=1)) - 1}")
pd.DataFrame(
    {
        "ch": prod.ch,
        "wave": wave,
        "d_ours": d_o,
        "e_ours": e_o,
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
