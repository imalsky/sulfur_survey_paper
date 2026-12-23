"""Write shift.py tables from the orbit and position refits: mk.py PLANET(npz name) RUN OUT_DIR."""
import csv, sys
from argparse import Namespace
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import spotcube
npz, pl, out = sys.argv[1:4]
name = {"hd189733b": "hd189733b_wide+hd189733b_more"}.get(pl, pl + ("_final" if pl in {"wasp96b", "toi1130b", "wasp166b"} else "_full"))
run, _ = spotcube.load(name, Namespace(data=None, add=[], soss=False)); o = run.obs
z = np.load(npz, allow_pickle=True); dets = sorted({k.rsplit("|", 1)[0] for k in z.files if "|" in k})
use = {}
for g in dict.fromkeys(run.g):
    q = np.flatnonzero(run.g == g); best = max(dets, key=lambda d: sum(np.any((np.abs(z[d + "|wl_lo"] - o["wl_lo"][i]) < 1e-5) & (np.abs(z[d + "|wl_hi"] - o["wl_hi"][i]) < 1e-5)) for i in q)); use[g] = best
for kind in ("visit", "all", "pos2"):
    w = csv.writer(open(f"{out}/{pl}.{kind}.csv", "w")); w.writerow("group wl_lo wl_hi dppm escale".split()); n = 0; v = []
    for i in range(len(run.g)):
        d = use[run.g[i]]; j = np.flatnonzero((np.abs(z[d + "|wl_lo"] - o["wl_lo"][i]) < 1e-5) & (np.abs(z[d + "|wl_hi"] - o["wl_hi"][i]) < 1e-5))
        if len(j) == 1 and d + "|" + kind in z.files and np.isfinite(z[d + "|" + kind][j[0]]): x = float(z[d + "|" + kind][j[0]] - z[d + "|base"][j[0]]); v.append(x); n += 1; w.writerow([run.g[i], repr(float(o["wl_lo"][i])), repr(float(o["wl_hi"][i])), x, 1])
    if not v: continue
    print(pl, kind, f"{n} of {len(run.g)} bins matched, change rms {np.std(v):.1f} ppm", use if kind == "visit" else "")
