"""Does subtracting the row level lower the light-curve scatter? (common-mode noise under the trace) or raise it
(the window's own noise)? Point-to-point scatter std(diff(f/median))/sqrt(2) of the summed spectra, per 50 nm bin and
for the white light, on the kept integrations, for pairs of arms that differ only by the row step.
F444W: scratch/nircam_miri_diffs/item1/outbg (eu against row_eu; raw against raw - rowoff_box).
F322W2: out/ (raw against rowonly = raw - rowoff_box; eu against row_eu).
"""
import glob

import numpy as np

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"
SETS = {
    "F444W": (f"{P}/nircam_miri_diffs/item1/outbg", 660, None, 738, 3.9, 5.0),
    "F322W2": (f"{P}/overnight/item1/out", 879, (6500, 7201), 15, 2.4, 4.0),
}


def p2p(f):
    f = f / np.median(f)
    return np.std(np.diff(f)) / np.sqrt(2) * 1e6


for name, (d, trim, spot, x0, w0, w1) in SETS.items():
    segs = [np.load(f) for f in sorted(glob.glob(f"{d}/seg*.npz"))]
    cat = {k: np.concatenate([s[k] for s in segs]) for k in ("eu", "row_eu", "raw", "rowoff_box")}
    cat["rowonly"] = cat["raw"] - cat["rowoff_box"]
    n = len(cat["eu"])
    keep = np.ones(n, bool)
    keep[:trim] = False
    if spot:
        keep[spot[0]:spot[1]] = False
    good = np.all([np.isfinite(cat[k]).all(0) for k in cat], axis=0)
    ncol = good.size
    edges = np.linspace(0, ncol, 21).astype(int)  # 20 column groups as a wavelength proxy
    print(f"== {name}: {keep.sum()} integrations, {good.sum()} columns")
    for a, b in (("eu", "row_eu"), ("raw", "rowonly")):
        ra, rb = [], []
        for i in range(20):
            c = np.zeros(ncol, bool)
            c[edges[i]:edges[i + 1]] = True
            c &= good
            ra.append(p2p(cat[a][keep][:, c].sum(1)))
            rb.append(p2p(cat[b][keep][:, c].sum(1)))
        ra, rb = np.array(ra), np.array(rb)
        wa, wb = p2p(cat[a][keep][:, good].sum(1)), p2p(cat[b][keep][:, good].sum(1))
        print(f"{b} vs {a}: column groups, median ratio of p2p scatter {np.median(rb / ra):.4f} "
              f"(min {np.min(rb / ra):.4f}, max {np.max(rb / ra):.4f}); white light {wa:.1f} -> {wb:.1f} ppm "
              f"(ratio {wb / wa:.4f})")
