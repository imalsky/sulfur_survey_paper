"""Step 0 on F444W: the reference against Table 4 (MRT), the production bar, where the slope sits, and the two
limb-darkening sets (ours, and their ld_file read as Kipping q). Writes logs/s0_tables.log (stdout) and
logs/s0_bins.csv.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"


def mrt(name):
    rows = []
    for line in open(f"{F.RAW}/{name}"):
        p = line.split()
        if len(p) == 4 and p[0][0].isdigit() and "." in p[0]:
            try:
                rows.append([float(p[0]), float(p[1]), float(p[2]), float(p[3])])
            except ValueError:
                pass
    return np.array(rows)


t4 = mrt("apjlad55e9t4_mrt.txt")
z, d_pub, e_pub = F.reference()
N = len(z)
print("== reference against Table 4 (MRT; its header has no offset note, Table 3's has G1: -163 ppm)")
print(f"rows: Table 4 {len(t4)}, reference {N}")
print(
    f"edges: max |low - MRT| {np.max(np.abs(z.wave_low - t4[:, 0])):.2e} um, max |high - MRT| "
    f"{np.max(np.abs(z.wave_hig - t4[:, 1])):.2e} um; widths {np.unique(np.round(t4[:, 1] - t4[:, 0], 4))}"
)
print(
    f"depth: max |ref - MRT| {np.max(np.abs(d_pub - t4[:, 2])):.2f} ppm; error: max |ref - MRT| "
    f"{np.max(np.abs(e_pub - t4[:, 3])):.2f} ppm (MRT is rounded to 1 ppm)"
)
ours_edges = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
print(f"our pub bins against Table 4: max edge difference {np.max(np.abs(ours_edges - t4[:, :2])):.2e} um")
w = 1 / t4[:, 3] ** 2
print(f"Table 4 weighted mean {np.sum(w * t4[:, 2]) / np.sum(w):.0f} ppm; Table 2 broadband F444W 5951 +- 28")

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
    f"{abs(s['slope']) / s['slope_err']:.2f} errors; median scatter_mult {prod.scatter_mult.median():.3f}"
)

print("\n== where the slope sits")
sig = np.hypot(prod.e.to_numpy(), e_pub)
for lo, hi, lab in (
    (3.89, 4.97, "all"),
    (3.95, 4.97, "without <3.95 um"),
    (3.89, 4.85, "without >4.85 um"),
    (3.95, 4.85, "without both ends"),
    (3.89, 4.43, "blue half"),
    (4.43, 4.97, "red half"),
    (4.0, 4.97, "without <4.0 um"),
    (4.1, 4.97, "without <4.1 um"),
):
    m = (wave > lo) & (wave < hi)
    ss = F.bar_slope(wave[m], prod.d.to_numpy()[m], prod.e.to_numpy()[m], d_pub[m], e_pub[m])
    print(
        f"{lab:22s} n {m.sum():3d}: slope {ss['slope']:+7.1f} +- {ss['slope_err_scaled']:5.1f} = "
        f"{ss['n_sigma']:5.2f}; offset {ss['offset']:+6.1f}"
    )
diff = s["diff"]
print("binned residual (ours - offset - published), ppm, in blocks of 8 bins (0.12 um):")
for k in range(N // 8):
    m = slice(8 * k, 8 * k + 8)
    ww = 1 / sig[m] ** 2
    print(
        f"  {wave[m][0]:.3f}-{wave[m][-1]:.3f}: {np.sum(ww * diff[m]) / np.sum(ww):+6.1f} +- "
        f"{1 / np.sqrt(np.sum(ww)):4.1f}"
    )
print("8 largest |resid| bins:")
for i in np.argsort(-np.abs(s["resid"]))[:8]:
    print(
        f"  ch {i:3d} {wave[i]:.4f} um: diff {diff[i]:+6.1f} ppm, resid {s['resid'][i]:+.2f}, ours {prod.d[i]:.0f} "
        f"+- {prod.e[i]:.0f}, published {d_pub[i]:.0f} +- {e_pub[i]:.0f}"
    )

print(
    "\n== Limb darkening (quadratic u): ours (Stage 4 exotic-ld_quad, MPS-ATLAS set 1, 3600 K, 4.695, +0.2) and "
    "theirs (their ld_file read as Kipping q, as their epf's limb_dark kipping2013 does)"
)
lc = F.load()
q = F.their_ld_file()
u_th = F.q_to_u(q)
u_ours = lc["ld_quad"]
print(" ch  wave   ours u1  u2    sum  | file q1  q2  | theirs u1  u2   sum | sum ours-theirs")
for i in list(range(0, N, 4)) + [N - 1]:
    print(
        f"{i:3d} {wave[i]:.3f}  {u_ours[i, 0]:.3f} {u_ours[i, 1]:.3f} {u_ours[i].sum():.3f} | {q[i, 0]:.4f} "
        f"{q[i, 1]:.4f} | {u_th[i, 0]:.4f} {u_th[i, 1]:.4f} {u_th[i].sum():.3f} | {u_ours[i].sum() - u_th[i].sum():+.3f}"
    )
x = wave - wave.mean()
for lab, u in (("ours", u_ours), ("theirs", u_th)):
    print(
        f"{lab}: u1+u2 mean {u.sum(1).mean():.3f}, trend {np.polyfit(x, u.sum(1), 1)[0]:+.4f} per um; "
        f"u1 trend {np.polyfit(x, u[:, 0], 1)[0]:+.4f}, u2 trend {np.polyfit(x, u[:, 1], 1)[0]:+.4f}"
    )
same = [i for i in range(1, N) if np.array_equal(q[i], q[i - 1])]
print(f"their file: rows equal to the row before: {same}")
print(
    f"their file q1 equal over rows: first {np.flatnonzero(q[:, 0] == q[0, 0]).tolist()}, last "
    f"{np.flatnonzero(q[:, 0] == q[-1, 0]).tolist()}"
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
        "q1_file": q[:, 0],
        "q2_file": q[:, 1],
        "u1_theirs": u_th[:, 0],
        "u2_theirs": u_th[:, 1],
    }
).to_csv(OUT / "s0_bins.csv", index=False)
