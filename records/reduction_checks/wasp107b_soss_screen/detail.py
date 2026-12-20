"""Detail around the WASP-107b SOSS T2 feature (scratch): fine bins, PCA step check, surrogates, masked refit."""

import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/c02a19f/code/reduction_pipeline")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step")
from white_fit import step_sigma  # noqa: E402
from refit import LD, model  # noqa: E402  (runs refit.py's prints once)
from scipy.optimize import least_squares  # noqa: E402

D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step"
TOP = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_SOSS"
T0 = 1.0058706
T2, T3 = 0.96305, 1.04869
d = np.load(f"{D}/resid.npz")
t1, r1, r2 = d["t1"], d["r1"], d["r2"]
print("\n=== 5-integration bins (ppm) near T2 and T3; integration = table row + 3 (manual_clip [0,3])")
for lo, hi in ((0.945, 0.975), (1.030, 1.060)):
    sel = np.flatnonzero((t1 >= lo) & (t1 < hi))
    for k in range(sel[0], sel[-1] + 1, 5):
        s = slice(k, k + 5)
        print(
            f"  int {k + 3:3d}-{k + 7:3d} t={t1[k]:.5f} ({(t1[k] - T0) * 24:+.3f} h, T2{(t1[k] - T2) * 24 * 60:+6.1f} min, "
            f"T3{(t1[k] - T3) * 24 * 60:+6.1f} min) o1 {np.nanmean(r1[s]) * 1e6:6.0f}  o2 {np.nanmean(r2[s]) * 1e6:6.0f}"
        )

print("\n=== exoTEDRF stability PCA components (secondpass), step statistic")
pca = np.loadtxt(
    f"{TOP}/exotedrf/secondpass/pipeline_outputs_directory/Stage2/jw01201008001_04101_00001_nis_stability.csv",
    delimiter=",",
    skiprows=1,
)
print("  shape", pca.shape)
for c in range(pca.shape[1]):
    s = step_sigma(pca[:, c])
    i = int(np.nanargmax(s))
    print(f"  component {c + 1:2d}: max {s[i]:5.2f} at int {i:3d}; at ints 296-302: {np.nanmax(s[296:303]):5.2f}")

print("\n=== phase-randomised surrogates of the order-1 residuals (as screen_null.py), 200")
res = r1[np.isfinite(r1)]
rng = np.random.default_rng(0)
amp = np.abs(np.fft.rfft(res - res.mean()))
big = np.array(
    [
        np.nanmax(step_sigma(np.fft.irfft(amp * np.exp(1j * rng.uniform(0, 2 * np.pi, amp.size)), n=res.size)))
        for _ in range(200)
    ]
)
print(
    f"  real {np.nanmax(step_sigma(res)):.2f}; surrogates above 7: {100 * np.mean(big > 7):.1f} %; "
    f"50/95/99 %: {np.percentile(big, 50):.2f} {np.percentile(big, 95):.2f} {np.percentile(big, 99):.2f}"
)
for det, r in (("order1", r1), ("order2", r2)):
    oot = r[np.isfinite(r) & ((t1 < 0.94835) | (t1 > 1.06339))]
    print(
        f"  {det}: out-of-transit max statistic {np.nanmax(step_sigma(oot)):.2f}; "
        f"binned-rms ratio at 15 ints {np.std([oot[k : k + 15].mean() for k in range(0, oot.size - 15, 15)]) * np.sqrt(15) / np.std(oot):.2f}"
    )

print("\n=== order-1 refit with integrations around T2 left out (diagnostic only; no rule allows it)")
from astropy.table import Table  # noqa: E402
import glob  # noqa: E402

for det in ("order1", "order2"):
    tab = Table.read(
        glob.glob(f"{TOP}/{det}/Stage5_white/S5_*/ap0_bg0/S5_*_Table_Save_white.txt")[0], format="ascii.ecsv"
    )
    t = np.asarray(tab["time"], float)
    y = np.ma.filled(np.ma.asarray(tab["lcdata"], dtype=float), np.nan)
    for lo, hi in (
        (0.9590, 0.9670),
        (
            0.9590,
            0.9670,
        ),
    ):
        keep = np.isfinite(y) & ~((t >= lo) & (t < hi))
        f = least_squares(
            lambda p: y[keep] - model(p, t[keep], LD[det]), [1.00587, 0.144, 18.0, 89.59, 1.0085, 2e-4], x_scale="jac"
        )
        r = y[keep] - model(f.x, t[keep], LD[det])
        s = step_sigma(r)
        i = int(np.nanargmax(s))
        print(
            f"  {det} without {lo:.4f}-{hi:.4f} ({np.sum(~keep & np.isfinite(y))} ints): rp={f.x[1]:.5f} "
            f"max {s[i]:.2f} at t={t[keep][i]:.5f}"
        )
        break
