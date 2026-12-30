"""Recover the unsmoothed F322W2 Pegasus spectrum behind Fig. 7: R(i) = fig(i) - box7(T3)(i) = c + (1/7) sum delta(j),
so delta(i+7) - delta(i) = 7 (R(i+1) - R(i)). Solve by least squares with the constant c and delta free, the
smallest-norm solution, and list bins where delta is not zero."""
import numpy as np
a = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/fig7_f322w2_curves.csv", delimiter=",", skiprows=1)
R = a[:, 1] - a[:, 2]
n = 100
# model R(i) = c + (1/7) sum_{j=i}^{i+6} delta_j  (i = 0..93 valid windows)
A = np.zeros((94, n + 1)); A[:, 0] = 1
for i in range(94):
    A[i, 1 + i:1 + i + 7] = 1 / 7
# sparse solution: try c = 40 and integer-ish delta via least squares with ridge on delta
for c in (40.0,):
    rhs = R - c
    M = A[:, 1:]
    d, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    print("c", c, "residual rms", np.std(rhs - M @ d).round(3))
    # the null space of M is 6-dim (periodic with period 7, zero sum); find the sparsest: greedy
    # direct recursion with delta=0 at the first 7 bins
    dd = np.zeros(n)
    for i in range(93):
        dd[i + 7] = dd[i] + 7 * (R[i + 1] - R[i])
    print("recursion with delta(0..6) = 0 and delta(i+7)-delta(i) = 7 dR; check window 0:", (R[0] - c - dd[:7].sum() / 7).round(3))
    T3 = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/beatty24_GJ3470b/apjlad55e9t3_mrt.txt", skiprows=20)
    for i in np.nonzero(np.abs(dd) > 1)[0]:
        print(f"  bin {i:3d} {T3[i,0]:.3f}-{T3[i,1]:.3f}: Table 3 {T3[i,2]:.0f} +- {T3[i,3]:.0f}; figure implies {T3[i,2] + c + dd[i]:.1f} (Table 3 + {c:.0f} {dd[i]:+.1f})")
    np.savetxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/fig7_unsmoothed.csv", np.column_stack([T3[:, :2].mean(1), T3[:, 2], T3[:, 2] + c + dd]), delimiter=",", header="wave_um,table3_ppm,fig7_implied_ppm", comments="")
