"""Validation and offset ladder from grid_fit.py outputs.

1. Their light curves fitted with their setup against the exoTEDRF table, on the table's own bins (mean and rms
   of the per-bin difference, and the mean in units of the table error).
2. Our light curves fitted with our setup against our Stage5_pub depths (checks the fitter).
3. The ladder per detector on bins_pub, every step a mean over bins of the per-bin depth difference:
   ours final (Stage5_pub) - table = [fitter residual] + [orbit] + [limb darkening] + [light curves] + [their
   fitter vs table], with the light-curve step taken under the paper's setup.

Reads out/grid_fit.csv and out/grid_fit_table.csv of this record folder.
The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: ladder.py ZEN_PARENT
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_now import ours, table  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "out"
g = pd.read_csv(OUT / "grid_fit.csv")
gt = pd.read_csv(OUT / "grid_fit_table.csv")


def nearest(w_from, w_to, tol):
    """Index of the nearest w_to entry for each w_from, and whether it lies within the fractional tolerance."""
    i = np.abs(w_from[:, None] - w_to[None, :]).argmin(1)
    return i, np.abs(w_from / w_to[i] - 1) < tol


for det in ("nrs1", "nrs2"):
    tab = table(det)
    t = gt[gt.det == det]
    w = 0.5 * (t.lo + t.hi).to_numpy()
    i, ok = nearest(w, tab.wave.to_numpy(), 1e-4)
    for col in ("theirs_pub", "theirs_pub_prior"):
        d = t[col].to_numpy()[ok] - tab.depth_ppm.to_numpy()[i[ok]]
        e = tab.err_ppm.to_numpy()[i[ok]]
        print(
            f"{det} {col:17s} - table, table bins: n {ok.sum()}, mean {d.mean():+.1f}, rms {d.std():.1f} ppm, "
            f"median {np.median(d):+.1f}, mean/err {np.mean(d / e):+.2f}"
        )
    s = g[g.det == det]
    o = ours(det)
    d = s.ours_ours.to_numpy() - o.depth_ppm.to_numpy()
    err = o.err_ppm.to_numpy()
    print(
        f"{det} ours_ours - Stage5_pub: mean {d.mean():+.1f}, rms {d.std():.1f} ppm (median bin error "
        f"{np.median(err):.0f})"
    )
    # table on bins_pub (nearest table bin; NRS2 bins sit 0.089 % low)
    wb = 0.5 * (s.lo + s.hi).to_numpy()
    j, okb = nearest(wb, tab.wave.to_numpy(), 1.3e-3)
    tb = tab.depth_ppm.to_numpy()[j]
    steps = {
        "ours final - table": o.depth_ppm.to_numpy() - tb,
        "  fitter: Stage5_pub - ours_ours": o.depth_ppm.to_numpy() - s.ours_ours.to_numpy(),
        "  orbit: ours_ours - ours_orbit (our LD)": s.ours_ours - s.ours_orbit,
        "  LD: ours_orbit - ours_pub (pub orbit)": s.ours_orbit - s.ours_pub,
        "  light curves: ours_pub - theirs_pub": s.ours_pub - s.theirs_pub,
        "  their LCs refit vs table: theirs_pub - table": s.theirs_pub.to_numpy() - tb,
        "  (alt) light curves under our setup: ours_ours - theirs_ours": s.ours_ours - s.theirs_ours,
        "  (alt) orbit on their LCs: theirs_ours - theirs_ld": s.theirs_ours - s.theirs_ld,
        "  (alt) PriorLD vs fixed on their LCs: theirs_pub_prior - theirs_pub": s.theirs_pub_prior - s.theirs_pub,
        "  (alt) PriorLD vs fixed on our LCs: ours_pub_prior - ours_pub": s.ours_pub_prior - s.ours_pub,
    }
    print(f"{det} ladder on {len(s)} bins_pub bins (median our error {np.median(err):.0f} ppm):")
    for k, v in steps.items():
        v = np.asarray(v)
        print(f"   {k:68s} {v.mean():+7.1f} ppm  ({np.mean(v) / np.median(err):+.2f} bin errors)  rms {v.std():5.1f}")
