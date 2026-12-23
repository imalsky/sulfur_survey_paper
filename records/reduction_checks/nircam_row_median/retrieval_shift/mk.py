"""Write shift.py tables: mk.py PLANET SLOPE_F322W2 SLOPE_F444W ESCALE OUT (ppm/um about each group's mean)."""
import csv, sys
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
from argparse import Namespace
import spotcube
pl, a, b, e, out = sys.argv[1], *map(float, sys.argv[2:5]), sys.argv[5]
run, _ = spotcube.load({"hd189733b": "hd189733b_wide+hd189733b_more"}.get(pl, pl + "_full"), Namespace(data=None, add=[], soss=False))
o = run.obs; w = csv.writer(open(out, "w")); w.writerow("group wl_lo wl_hi dppm escale".split())
for g, sl in (("F322W2", a), ("F444W", b)):
    q = run.g == g; c = (o["wl_lo"][q] + o["wl_hi"][q]) / 2
    for lo, hi, x in zip(o["wl_lo"][q], o["wl_hi"][q], c): w.writerow([g, repr(float(lo)), repr(float(hi)), sl * (x - c.mean()), e])
