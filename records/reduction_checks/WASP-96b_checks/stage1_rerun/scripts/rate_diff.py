"""Per-pixel rateints difference between two Stage 1 runs (B - A), NRS1 aperture (trace +-4, columns 600-2039).

usage: rate_diff.py STAGE1_RUN_A STAGE1_RUN_B
Prints, for aperture pixels in bins of their median count rate: the mean difference B - A (DN/s) out of transit and
in transit (integrations 65-140), and the ratio of the in-transit change to the pixel's own in-transit drop.
Also the white aperture sums: depth of A, B and of the difference's transit-shaped part (B - A regressed on A).
"""

import glob
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

X0, X1 = 600, 2040


def load(run):
    fs = sorted(glob.glob(f"{run}/*rateints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in fs])[:, :, X0:X1]
    dq = np.concatenate([fits.getdata(f, "DQ") for f in fs])[:, :, X0:X1]
    t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in fs])
    return sci, dq, t


a, dqa, t = load(sys.argv[1])
b, dqb, _ = load(sys.argv[2])
bad = (((dqa | dqb) & 1) > 0).any(axis=0) | np.logical_not(np.isfinite(a).all(axis=0) & np.isfinite(b).all(axis=0))
med = np.median(np.where(bad[None], 0.0, a), axis=0)
trace = np.argmax(med, axis=0)
rel = np.arange(a.shape[1])[:, None] - trace[None, :]
ap = (np.abs(rel) <= 4) & np.logical_not(bad)
i = np.arange(a.shape[0])
tin = (i >= 70) & (i < 136)  # full transit (inside second and third contact, roughly)
oot = (i < 60) | (i >= 146)
d = b - a
rate = med[ap]
dout = d[oot][:, ap].mean(axis=0)
din = d[tin][:, ap].mean(axis=0)
drop = a[oot][:, ap].mean(axis=0) - a[tin][:, ap].mean(axis=0)
edges = np.quantile(rate, [0, 0.5, 0.8, 0.95, 0.99, 1.0])
print("rate bin (DN/s)        npix   B-A out    B-A in   (B-A in - out)/drop_A")
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (rate >= lo) & (rate <= hi)
    print(
        f"{lo:9.1f}-{hi:9.1f} {m.sum():6d} {dout[m].mean():9.3f} {din[m].mean():9.3f} "
        f"{(din[m] - dout[m]).sum() / drop[m].sum():+.4f}"
    )
u = M.stagger_quad([2.87], [3.72])[0]
z = np.zeros(t.size, bool)
fa = a[:, ap].sum(axis=1)
fb = b[:, ap].sum(axis=1)
print(
    f"aperture sums: depth A {M.fit(t, fa, z, u):.1f}  B {M.fit(t, fb, z, u):.1f}; sum B-A out {fb[oot].mean() - fa[oot].mean():.1f} DN/s "
    f"in {fb[tin].mean() - fa[tin].mean():.1f}; sum A out {fa[oot].mean():.1f}"
)
