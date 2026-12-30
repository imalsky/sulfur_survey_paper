"""Ashtari et al. 2026 Figure 2 (PDF page 6, vector): marker positions of each pipeline (top panel) and of the
residual panel, mapped to data units by a linear fit to the journal table, and the per-bin difference figure minus
table. usage: fig2.py  (reads p6.svg from pdftocairo -svg; writes fig2.log, fig2_points.csv)"""
import re
import numpy as np, pandas as pd
svg = open("p6.svg").read()
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/aj172_275_HAT-P-1b/dbf2.txt"
rows = [[float(x) for x in l.split()] for l in open(P) if len(l.split()) == 9 and l.split()[0][0].isdigit() and "." in l.split()[0]]
tab = np.array(rows)
out = open("fig2.log", "w")
def say(s): print(s); print(s, file=out)
COL = {"Eureka": "0%,0%,100%", "FIREFLy": "0%,50.195312%,0%", "Tswift": "100%,0%,0%",
       "FIREFLy-Eureka": "50.195312%,0%,50.195312%", "Tswift-Eureka": "100%,54.901123%,0%"}
def markers(c):
    pts = re.findall(r'<path style="fill-rule:nonzero;fill:rgb\(' + re.escape(c) + r'\)[^>]*transform="matrix\(([^)]*)\)"', svg)
    return np.array([[float(v) for v in p.split(",")[4:6]] for p in pts])
def vbars(c):
    segs = re.findall(r'<path style="fill:none;stroke-width:1.5;[^"]*stroke:rgb\(' + re.escape(c) + r'\);[^"]*" d="M ([-\d.]+) ([-\d.]+) L ([-\d.]+) ([-\d.]+) " transform="matrix\(([^)]*)\)"', svg)
    v = []
    for x1, y1, x2, y2, m in segs:
        a, b, cc, d, e, f = [float(t) for t in m.split(",")]
        X1, Y1, X2, Y2 = a * float(x1) + e, d * float(y1) + f, a * float(x2) + e, d * float(y2) + f
        v.append((X1, Y1, X2, Y2))
    return np.array(v)
recs = {}
for name in ("Eureka", "FIREFLy", "Tswift"):
    m = markers(COL[name])
    m = m[np.argsort(m[:, 0])]
    # drop the legend marker: the one whose x is left of the data and isolated in y
    b = vbars(COL[name])
    vert = b[np.abs(b[:, 0] - b[:, 2]) < 1e-3]
    hor = b[np.abs(b[:, 1] - b[:, 3]) < 1e-3]
    say(f"{name}: {len(m)} markers, {len(vert)} vertical bars, {len(hor)} horizontal bars")
    # pair each vertical bar with its marker by x
    vx = vert[:, 0]; vy = 0.5 * (vert[:, 1] + vert[:, 3]); vh = 0.5 * np.abs(vert[:, 1] - vert[:, 3])
    o = np.argsort(vx); vx, vy, vh = vx[o], vy[o], vh[o]
    recs[name] = (vx, vy, vh)
ref = {"Eureka": (2, 3, 4), "FIREFLy": (5, 6, 6), "Tswift": (7, 8, 8)}
rowsout = []
for name, (vx, vy, vh) in recs.items():
    if len(vx) == len(tab) + 1:  # one bar is the legend entry: drop the one whose removal best maps x to wavelength
        best = min(range(len(vx)), key=lambda q: np.std(np.polyval(np.polyfit(np.delete(vx, q), tab[:, 0], 1), np.delete(vx, q)) - tab[:, 0]))
        vx, vy, vh = np.delete(vx, best), np.delete(vy, best), np.delete(vh, best)
    if len(vx) != len(tab):
        say(f"{name}: {len(vx)} bars against {len(tab)} table rows; skipped"); continue
    i, j, k = ref[name]
    A = np.vstack([vy, np.ones_like(vy)]).T
    coef, *_ = np.linalg.lstsq(A, tab[:, i], rcond=None)
    fd = A @ coef
    fe = vh * abs(coef[0])
    te = 0.5 * (tab[:, j] + tab[:, k])
    ax = np.polyfit(vx, tab[:, 0], 1)
    fw = np.polyval(ax, vx)
    say(f"{name}: depth scale {coef[0]:.4f} ppm/pt; figure minus table depth: rms {np.std(fd - tab[:, i]):.2f} ppm, max |.| {np.max(np.abs(fd - tab[:, i])):.2f}; "
        f"error rms {np.std(fe - te):.2f} ppm, max {np.max(np.abs(fe - te)):.2f}; wavelength rms {np.std(fw - tab[:, 0])*1e3:.2f} nm")
    big = np.flatnonzero(np.abs(fd - tab[:, i]) > 3)
    for b in big:
        say(f"   {tab[b,0]:.3f} um: table {tab[b,i]:.0f}, figure {fd[b]:.1f}")
    for b in range(len(tab)):
        rowsout.append({"pipeline": name, "wave_table": tab[b, 0], "wave_fig": fw[b], "depth_table": tab[b, i], "depth_fig": fd[b], "err_table": te[b], "err_fig": fe[b]})
pd.DataFrame(rowsout).to_csv("fig2_points.csv", index=False)
# residual panel: FIREFLy - Eureka and Tswift - Eureka in sigma, as plotted, against the table
for name, num in (("FIREFLy-Eureka", 5), ("Tswift-Eureka", 7)):
    m = markers(COL[name]); m = m[np.argsort(m[:, 0])]
    say(f"{name}: {len(m)} markers")
    if len(m) == len(tab) + 1:
        # legend marker sits above the data band: drop the one with extreme y
        m = np.delete(m, np.argmin(m[:, 1]) if False else np.argmax(np.abs(m[:, 1] - np.median(m[:, 1]))), axis=0)
    if len(m) != len(tab):
        continue
    sig = 0.5 * (tab[:, 3] + tab[:, 4])
    cand = {"(X-E)/sigma_E": (tab[:, num] - tab[:, 2]) / sig,
            "(X-E)/hypot": (tab[:, num] - tab[:, 2]) / np.hypot(sig, tab[:, num + 1])}
    for cn, v in cand.items():
        A = np.vstack([m[:, 1], np.ones(len(m))]).T
        c, *_ = np.linalg.lstsq(A, v, rcond=None)
        say(f"   as {cn}: rms of figure minus table {np.std(A @ c - v):.3f} sigma")
    A = np.vstack([m[:, 1], np.ones(len(m))]).T
    c, *_ = np.linalg.lstsq(A, cand["(X-E)/sigma_E"], rcond=None)
    r = A @ c - cand["(X-E)/sigma_E"]
    for b in np.flatnonzero(np.abs(r) > 0.1):
        say(f"   {tab[b,0]:.3f} um: table {cand['(X-E)/sigma_E'][b]:+.2f}, figure {A[b] @ c:+.2f}")
