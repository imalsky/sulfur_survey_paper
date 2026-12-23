"""Zooms with column-smoothed frames: predicted order-1 (red) and order-2 (orange) centres with the calibrated geometry, and order 1 with the header geometry alone (green)."""
import sys; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, geom
from scipy.ndimage import uniform_filter1d, median_filter
Z = [("TOI-1130b", "6715686146214162432", (0, 700, 85, 200)), ("WASP-39b", "3643098772089343104", (500, 1200, 0, 45)), ("WASP-39b", "3643098772089343104", (350, 1000, 85, 250)), ("TOI-1130b", "6715686975145766528", (950, 1700, 0, 255))]
f_, ax = plt.subplots(2, 2, figsize=(20, 13))
for a, (v, s, (x0, x1, y0, y1)) in zip(ax.flat, Z):
    fr = Frame(v); d = median_filter(np.nan_to_num(fr.d), size=(1, 15)); z = d[y0:y1, x0:x1]; lo, hi = np.percentile(z, [2, 88])
    a.imshow(z, origin="lower", aspect="auto", cmap="gray", vmin=lo, vmax=hi, extent=(x0, x1, y0, y1))
    ids, dx, dy, r, t = fr.off; i = ids.index(s); g = geom.GEO; q = complex(dx[i], dy[i]) / complex(*g); x = np.arange(2048 + PADX)
    for X, Y, c in ((x + dx[i], fr.y[1] + dy[i], "r"), (x + dx[i], fr.y[2] + dy[i], "orange"), (x + q.real, fr.y[1] + q.imag, "lime")): a.plot(X, Y, "--", c=c, lw=1)
    a.set_xlim(x0, x1); a.set_ylim(y0, y1); a.set_title(f"{v} {s} dx {dx[i]:.0f} dy {dy[i]:.0f} (header {q.real:.0f}, {q.imag:.0f})")
plt.tight_layout(); plt.savefig(O + "zoom.png", dpi=65)
