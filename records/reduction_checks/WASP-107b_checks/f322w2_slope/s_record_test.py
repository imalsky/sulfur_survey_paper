"""Which reading of their record made the published spectrum: the epf as filed (c1 twice, no c2: a linear trend) or
the text (a quadratic trend). Also the curvature our untrimmed light curves hold, the neighbour jumps of both
limb-darkening sets, and the refits against the record's Pegasus and tshirt spectra.
Writes logs/s_record_test.log (stdout).
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
prod = F.production()
_, d_pub, e_pub = F.reference()
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
x = wave - wave.mean()
case = {
    n: pd.read_csv(OUT / f"case_{n}.csv")
    for n in (
        "base",
        "eureka_all",
        "eureka_all_quad",
        "eureka_quad_but_ld",
        "ld_theirs",
        "trim_none",
        "sys_quad_no_trim",
        "sys_quad",
    )
}


def detrend(y, w):
    return y - np.polyval(np.polyfit(x, y, 1, w=w), x)


print("== Bin-by-bin: published minus refit(linear) against refit(quadratic) minus refit(linear), both detrended")
sig = np.hypot(e_prod, e_pub)
lin, quad = case["eureka_all"].d.to_numpy(), case["eureka_all_quad"].d.to_numpy()
a = detrend(d_pub - lin, 1 / sig)
b = detrend(quad - lin, 1 / sig)
k = np.sum(a * b / sig**2) / np.sum(b * b / sig**2)
ke = 1 / np.sqrt(np.sum(b * b / sig**2))
chi_a = np.sum(((a - k * b) / sig) ** 2) / (len(a) - 3)
print(
    f"coefficient {k:+.2f} +- {ke * np.sqrt(chi_a):.2f} (scaled; 1: they fitted c2, 0: they did not); "
    f"rms of (quad - lin) after the line {np.std(b):.1f} ppm, of (pub - lin) {np.std(a):.1f} ppm"
)
for n in ("eureka_all", "eureka_all_quad", "eureka_quad_but_ld", "base"):
    s = F.bar_slope(wave, case[n].d.to_numpy(), e_prod, d_pub, e_pub)
    print(
        f"  {n:20s} against published: chi2/dof about the line {s['chi2dof']:.4f}, rms of diff after line "
        f"{np.std(detrend(case[n].d.to_numpy() - d_pub, 1 / sig)):.1f} ppm"
    )

print(
    "\n== Errors: median error / published error (their errors are NUTS posteriors with a free white-noise multiplier)"
)
for n in ("eureka_all", "eureka_all_quad", "base", "sys_quad", "sys_quad_no_trim"):
    print(f"  {n:20s} LSQ error / published {np.median(case[n].e / e_pub):.3f}")
w_p, _, d_p, e_p = F.record_spectrum("pegasus")
w_t, _, d_t, e_t = F.record_spectrum("tshirt")
w_e, _, d_e, e_e = F.record_spectrum("eureka")
print(
    f"  their Eureka! / Pegasus {np.median(e_e / e_p):.3f}; our production / published {np.median(e_prod / e_pub):.3f}"
)

print("\n== Curvature in our light curves with no trim: quadratic minus linear (our LD, our orbit)")
t0, t1 = case["trim_none"], case["sys_quad_no_trim"]
same = bool((t0.n == t1.n).all())
scale = t0.chi2 / (t0.n - 3)
dchi = (t1.chi2 - t0.chi2) / scale
print(
    f"same points: {same}; summed scaled chi2 change {dchi.sum():+.1f} for 100 extra parameters; channels with "
    f"drop > 4: {(dchi < -4).sum()}, > 9: {(dchi < -9).sum()}"
)
c2 = t1.c2.to_numpy()
print(
    f"c2 (per day^2, on the normalized flux): median {np.median(c2):+.4f}, mean {c2.mean():+.4f} +- "
    f"{c2.std(ddof=1) / np.sqrt(len(c2)):.4f}; trend with wavelength {np.polyfit(x, c2, 1)[0]:+.4f} per um"
)
t2, t3 = case["base"], case["sys_quad"]
dchi2 = (t3.chi2 - t2.chi2) / (t2.chi2 / (t2.n - 3))
c2b = t3.c2.to_numpy()
print(
    f"with our 90-integration trim: summed scaled chi2 change {dchi2.sum():+.1f}; c2 median {np.median(c2b):+.4f}, "
    f"mean {c2b.mean():+.4f} +- {c2b.std(ddof=1) / np.sqrt(len(c2b)):.4f}"
)

print("\n== Neighbour jumps of the limb-darkening sets (the signature of errors_found.md item 18)")
lc = F.load()
u_o, u_t = lc["ld_quad"], F.q_to_u(F.their_ld_file())
for lab, u in (("ours", u_o), ("theirs", u_t)):
    du = np.abs(np.diff(u, axis=0))
    print(
        f"  {lab}: largest |du1| {du[:, 0].max():.4f} (ch {du[:, 0].argmax()}), |du2| {du[:, 1].max():.4f} "
        f"(ch {du[:, 1].argmax()}); median |du1| {np.median(du[:, 0]):.4f}, |du2| {np.median(du[:, 1]):.4f}"
    )

print("\n== Refits against the record's other reductions")
for n in ("base", "ld_theirs", "eureka_all", "eureka_all_quad", "eureka_quad_but_ld"):
    d = case[n].d.to_numpy()
    out = []
    for lab, dd, ee in (("Eureka!", d_e, e_e), ("Pegasus", d_p, e_p), ("tshirt", d_t, e_t)):
        s = F.bar_slope(wave, d, e_prod, dd, ee)
        out.append(
            f"{lab} {s['slope']:+6.1f} +- {s['slope_err_scaled']:4.1f} = {s['n_sigma']:4.2f} (med {s['med_abs']:.2f})"
        )
    print(f"  {n:20s} " + "; ".join(out))

print(
    "\n== Control for the bin-by-bin test: the same regression with the record's other spectra in place of the "
    "published one (Pegasus is stated quadratic; tshirt's trend is not read)"
)
for lab, dd, ee in (("Eureka! (published)", d_e, e_e), ("Pegasus", d_p, e_p), ("tshirt", d_t, e_t)):
    sg = np.hypot(e_prod, ee)
    a = detrend(dd - lin, 1 / sg)
    b = detrend(quad - lin, 1 / sg)
    kk = np.sum(a * b / sg**2) / np.sum(b * b / sg**2)
    ch = np.sum(((a - kk * b) / sg) ** 2) / (len(a) - 3)
    print(f"  {lab:20s} coefficient {kk:+.2f} +- {np.sqrt(ch / np.sum(b * b / sg**2)):.2f}")
q0 = case["base"].d.to_numpy()
qb = detrend(case["sys_quad"].d.to_numpy() - q0, 1 / sig)
a = detrend(d_pub - q0, 1 / sig)
print(
    f"  our recipe: published minus base against sys_quad minus base: "
    f"{np.sum(a * qb / sig**2) / np.sum(qb * qb / sig**2):+.2f}"
)

print("\n== Our recipe with the quadratic trend, against the record's three spectra")
for n in ("sys_quad", "sys_quad_no_trim"):
    d = case[n].d.to_numpy()
    for err_lab, ee_o in (("production errors", e_prod), ("own LSQ errors", case[n].e.to_numpy())):
        out = []
        for lab, dd, ee in (("Eureka!", d_e, e_e), ("Pegasus", d_p, e_p), ("tshirt", d_t, e_t)):
            s = F.bar_slope(wave, d, ee_o, dd, ee)
            out.append(
                f"{lab} {s['slope']:+6.1f} +- {s['slope_err_scaled']:4.1f} = {s['n_sigma']:4.2f} "
                f"(med {s['med_abs']:.2f}, err ratio {np.median(ee_o / ee):.2f})"
            )
        print(f"  {n:16s} {err_lab}: " + "; ".join(out))
