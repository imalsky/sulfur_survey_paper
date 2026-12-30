"""Test what Beatty et al. 2024 Fig. 7 plots: compare its Pegasus curves (vector vertices, page 16) with smoothed
Table 3 (F322W2) and Table 4 (F444W) under several kernels. Axis map from the tick marks: x ticks every 0.1 um
starting at 2.4 um, y ticks every 20 ppm with the top tick at 6200 ppm (checked by the fitted scale b).
usage: fig7_compare.py PATHS.npy"""
import sys

import numpy as np

RAW = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/beatty24_GJ3470b"
PEG322 = "rgb(14.572144%,29.353333%,49.845886%)"
PEG444 = "rgb(42.353821%,16.934204%,42.581177%)"
EUR322 = "rgb(24.928284%,56.484985%,55.865479%)"
TSH322 = "rgb(48.94104%,72.854614%,56.750488%)"


def mrt(name):
    rows = []
    for line in open(f"{RAW}/{name}"):
        p = line.split()
        if len(p) == 4:
            try:
                rows.append([float(v) for v in p])
            except ValueError:
                pass
    return np.array(rows)


def wave(X):
    return 2.4 + (X - 91.64) / 171.05


def depth(Y):
    return 6200 - (Y - 66.2) / 6.7068 * 20


K = {
    "box3_valid": np.ones(3) / 3,
    "box5_valid": np.ones(5) / 5,
    "box7_valid": np.ones(7) / 7,
    "box3x3_valid": np.convolve(np.convolve(np.ones(3), np.ones(3)), np.ones(3)) / 27,
    "box3x2_valid": np.convolve(np.ones(3), np.ones(3)) / 9,
}
paths = {c: (X, Y) for c, w, X, Y in np.load(sys.argv[1], allow_pickle=True)}
for tag, col, tab in (("F322W2 Pegasus", PEG322, "apjlad55e9t3_mrt.txt"), ("F444W Pegasus", PEG444, "apjlad55e9t4_mrt.txt")):
    t = mrt(tab)
    wm = t[:, :2].mean(1)
    X, Y = paths[col]
    fw, fd = wave(X), depth(Y)
    print(f"== {tag}: table {len(t)} bins, curve {len(fw)} vertices, curve wave {fw[0]:.4f}-{fw[-1]:.4f}")
    for name, k in K.items():
        n = len(k)
        sm = np.convolve(t[:, 2], k, mode="valid")
        ws = np.convolve(wm, k, mode="valid")
        if len(sm) != len(fd):
            print(f"  {name:14s} {len(sm)} points: count does not match")
            continue
        A = np.column_stack([np.ones(len(sm)), sm])
        co, *_ = np.linalg.lstsq(A, fd, rcond=None)
        r = fd - A @ co
        r1 = fd - sm
        print(f"  {name:14s} wave max|dx| {np.max(np.abs(ws - fw)) * 1e3:.2f} nm; free a+b*sm: b {co[1]:.4f} rms {r.std():.2f} ppm;"
              f" identity: mean offset {r1.mean():+.2f} rms {r1.std():.2f} max {np.abs(r1 - r1.mean()).max():.2f} ppm")
    # slope of the plotted curve minus the unsmoothed table at the same centres
X, Y = paths[EUR322]
print("Eureka! F322W2 curve mean", depth(Y).mean().round(1), "tshirt", depth(paths[TSH322][1]).mean().round(1))

# residual of the F322W2 Pegasus curve against 7-point boxcar of Table 3: its shape and slope
t = mrt("apjlad55e9t3_mrt.txt")
wm = t[:, :2].mean(1)
X, Y = paths[PEG322]
fw, fd = wave(X), depth(Y)
k7 = np.ones(7) / 7
sm = np.convolve(t[:, 2], k7, mode="valid")
r = fd - sm
x = fw - fw.mean()
co = np.polyfit(x, r, 1)
print(f"F322W2 Pegasus curve minus box7(Table 3): mean {r.mean():+.2f} ppm, slope {co[0]:+.2f} ppm/um, rms about line {np.std(r - np.polyval(co, x)):.2f}")
for lo in np.arange(2.5, 3.9, 0.15):
    m = (fw >= lo) & (fw < lo + 0.15)
    print(f"  {lo:.2f}-{lo + 0.15:.2f}: {r[m].mean():+6.1f} ppm (n {m.sum()})")
np.savetxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/fig7_f322w2_curves.csv",
           np.column_stack([fw, fd, sm, depth(paths[EUR322][1]), depth(paths[TSH322][1])]), delimiter=",",
           header="wave_um,fig7_pegasus_ppm,box7_table3_ppm,fig7_eureka_ppm,fig7_tshirt_ppm", comments="")
