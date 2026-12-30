"""Digitise the fitted q1 (panel a) and q2 (panel b) per bin from Sing et al. 2024 Extended Data Fig. 3 (e6.jpg).

Every circle's x is known: the bin centres of their 576-bin table (pass-bar reference files), through the tick
calibration (calib.json). Only y is fitted. Model of the image: each marker is a dark ring (R_IN <= d <= R_OUT)
around a salmon disk, drawn in wavelength order, each covering the earlier ones inside R_OUT. The y of every marker
is found by coordinate descent on the pixel mismatch between this rendered dark mask and the image's dark mask
(legend, panel letters and frame lines are left out of the comparison), starting from the peaks of a ring filter.
Per bin it records the loss gap to the best alternative more than 3 px away and the visible fraction of its ring;
a bin is 'ambiguous' when the gap is under GAP_MIN pixels or less than VIS_MIN of its ring is visible.
usage: digitise.py [synthetic]   ('synthetic' renders a test image from known y's first and digitises that)
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import gaussian_filter

HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/ld_fig"
IMG = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/arxiv_src/e6.jpg"
REF = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/WASP-107b"
R_IN, R_OUT = float(os.environ.get("R_IN", 3.6)), float(os.environ.get("R_OUT", 6.8))
GAP_MIN, VIS_MIN = 8, 0.25
cal = json.load(open(f"{HERE}/calib.json"))
SYN = len(sys.argv) > 1 and sys.argv[1] == "synthetic"

a = np.asarray(Image.open(IMG).convert("RGB")).astype(float)
H, Wd = a.shape[:2]
obs = a.sum(2) < 300
valid = np.ones((H, Wd), bool)
# the blue model lines are drawn over the markers: their pixels (dilated by 1) say nothing about the rings
from scipy.ndimage import binary_dilation

blue = (a[..., 2] > 150) & (a[..., 2] - a[..., 0] > 60)
valid[binary_dilation(blue, iterations=1)] = False
valid[20:185, 1465:2095] = False  # legend
valid[25:75, 195:250] = False  # 'a'
valid[530:580, 195:250] = False  # 'b'
for r in (11, 12, 13, 485, 486, 487, 518, 519, 520, 992, 993, 994):
    valid[r] = False
valid[:, 126:132] = False
valid[:, 2100:2106] = False

wave = np.concatenate([pd.read_csv(f"{REF}/G395H_NRS{d}_Sing.csv").wave.to_numpy() for d in (1, 2)])
# marker x: tick calibration plus a per-detector offset measured from the error bars (env XOFF1, XOFF2, px); EXTRA1
# markers bluer than the table's first NRS1 bin (seen in the figure) are modelled at the table spacing and dropped
XOFF1, XOFF2 = float(os.environ.get("XOFF1", 0.6)), float(os.environ.get("XOFF2", -1.1))
EXTRA1 = int(os.environ.get("EXTRA1", 3))
X = cal["x_px_per_um"] * wave + cal["x0"] + np.where(np.arange(576) < 288, XOFF1, XOFF2)
SP1 = np.median(np.diff(X[:288]))
X = np.concatenate([X[0] - SP1 * np.arange(EXTRA1, 0, -1), X])
NEXTRA = EXTRA1
PANELS = {"q1": (cal["ya"], 8.0, 490.0), "q2": (cal["yb"], 515.0, 998.0)}


def render(xs, ys, x0, x1, y0, y1):
    """Dark mask predicted in the box [y0:y1, x0:x1] from circles (xs, ys) in drawing order."""
    yy, xx = np.mgrid[y0:y1, x0:x1]
    top = np.full(yy.shape, -1)
    ring = np.zeros(yy.shape, bool)
    for k, (xc, yc) in enumerate(zip(xs, ys)):
        d = np.hypot(xx - xc, yy - yc)
        cov = d <= R_OUT
        top[cov] = k
        ring[cov] = (d[cov] >= R_IN)
    return ring & (top >= 0)


def make_synthetic(ys_true, panel_rows):
    """A test image: the rendered rings of the true y's, blurred like the JPEG, thresholded as the real one."""
    img = np.zeros((H, Wd))
    y0, y1 = panel_rows
    img[y0:y1, :] = render(X, ys_true, 0, Wd, y0, y1)[:, :]
    return gaussian_filter(img, 0.6) > 0.5


def digitise(obsmask, panel):
    coef, lo, hi = PANELS[panel]
    y0, y1 = int(lo), int(hi)
    # ring filter score: dark on the ring, not dark inside
    k = np.arange(-8, 9)
    yy, xx = np.meshgrid(k, k, indexing="ij")
    d = np.hypot(xx, yy)
    t = np.where((d >= R_IN) & (d <= R_OUT), 1.0, np.where(d < R_IN - 0.5, -1.0, 0.0))
    from scipy.signal import fftconvolve

    sub = obsmask[y0:y1].astype(float) * valid[y0:y1]
    score = fftconvolve(sub, t[::-1, ::-1], mode="same")
    n = len(X)
    cands = []
    for i in range(n):
        c = int(round(X[i]))
        col = score[:, c - 1:c + 2].max(1)
        pk = [j for j in range(1, len(col) - 1) if col[j] >= col[j - 1] and col[j] >= col[j + 1] and col[j] > 8]
        pk = sorted(pk, key=lambda j: -col[j])[:10]
        cands.append([y0 + j for j in pk] or [0.5 * (y0 + y1)])
    ys = np.array([c[0] for c in cands], float)

    def local_loss(i, yi):
        x0, x1 = int(X[i] - R_OUT - 1), int(X[i] + R_OUT + 2)
        near = np.where(np.abs(X - X[i]) < 2 * R_OUT + 2)[0]
        loss = 0
        for yc in {ys[i], yi}:
            b0, b1 = max(int(yc - R_OUT - 1), y0), min(int(yc + R_OUT + 2), y1)
            yv = ys[near].copy()
            yv[near == i] = yi
            pred = render(X[near], yv, x0, x1, b0, b1)
            m = valid[b0:b1, x0:x1]
            loss += np.sum((pred != obsmask[b0:b1, x0:x1]) & m)
        return loss

    for sweep in range(5):
        changed = 0
        for i in range(n):
            opts = set(cands[i]) | {ys[i] + s for s in np.arange(-2, 2.01, 0.5)}
            opts = [o for o in opts if y0 - 2 <= o <= y1 + 2]
            losses = {o: local_loss(i, o) for o in opts}
            best = min(losses, key=losses.get)
            if best != ys[i]:
                ys[i] = best
                changed += 1
        if changed == 0:
            break
    # quality: loss gap to the best alternative more than 3 px away; visible ring fraction
    gap, vis = np.zeros(n), np.zeros(n)
    for i in range(n):
        base = local_loss(i, ys[i])
        alts = [o for o in set(cands[i]) | set(np.arange(y0, y1, 3.0)) if abs(o - ys[i]) > 3]
        gap[i] = min(local_loss(i, o) for o in alts) - base if alts else np.inf
        x0, x1 = int(X[i] - R_OUT - 1), int(X[i] + R_OUT + 2)
        b0, b1 = int(ys[i] - R_OUT - 1), int(ys[i] + R_OUT + 2)
        near = np.where(np.abs(X - X[i]) < 2 * R_OUT + 2)[0]
        later = near[near > i]
        yy2, xx2 = np.mgrid[b0:b1, x0:x1]
        dd = np.hypot(xx2 - X[i], yy2 - ys[i])
        own = (dd >= R_IN) & (dd <= R_OUT)
        cov = np.zeros_like(own)
        for j in later:
            cov |= np.hypot(xx2 - X[j], yy2 - ys[j]) <= R_OUT
        vis[i] = (own & np.logical_not(cov)).sum() / max(own.sum(), 1)
    q = (ys - coef[1]) / coef[0]
    return ys, q, gap, vis


out = {}
for panel in ("q1", "q2"):
    if SYN:
        coef, lo, hi = PANELS[panel]
        real = pd.read_csv(f"{HERE}/digitised.csv")[panel].to_numpy()
        real = np.concatenate([np.full(NEXTRA, real[0]), real])
        rng = np.random.default_rng(1)
        ys_true = np.clip(coef[0] * real + coef[1] + rng.normal(0, 0.3, len(real)), lo + 4, hi - 4)
        m = make_synthetic(ys_true, (int(lo), int(hi)))
        obs_p = obs.copy()
        obs_p[int(lo):int(hi)] = m[int(lo):int(hi)]
        ys, q, gap, vis = digitise(obs_p, panel)
        amb = ((gap < GAP_MIN) | (vis < VIS_MIN))[NEXTRA:]
        ys, ys_true = ys[NEXTRA:], ys_true[NEXTRA:]
        err = (ys - ys_true) / abs(coef[0])
        line = (f"synthetic {panel}: recovered |error| median {np.median(np.abs(err)):.4f}, 90% {np.percentile(np.abs(err), 90):.4f}; "
                f"wrong by > 3 px in {np.mean(np.abs(ys - ys_true) > 3):.3f} of all, {np.mean(np.abs(ys - ys_true)[np.logical_not(amb)] > 3):.3f} "
                f"of non-ambiguous; ambiguous {amb.sum()}")
        print(line, flush=True)
        out[panel] = line
    else:
        ys, q, gap, vis = digitise(obs, panel)
        out[panel] = q[NEXTRA:]
        out[f"{panel}_gap"] = gap[NEXTRA:]
        out[f"{panel}_vis"] = vis[NEXTRA:]
        out[f"{panel}_amb"] = ((gap < GAP_MIN) | (vis < VIS_MIN))[NEXTRA:]
        # total mismatch of the whole panel model (to choose offsets)
        coef, lo, hi = PANELS[panel]
        pred = render(X, ys, 0, Wd, int(lo), int(hi))
        tot = int(np.sum((pred != obs[int(lo):int(hi)]) & valid[int(lo):int(hi)]))
        print(f"TOTAL {panel} XOFF1 {XOFF1} XOFF2 {XOFF2} EXTRA1 {EXTRA1}: mismatch {tot}", flush=True)
        print(panel, "done; ambiguous", out[f"{panel}_amb"].sum(), flush=True)
if SYN:
    with open(f"{HERE}/synthetic.log", "w") as f:
        f.write(f"R_IN {R_IN} R_OUT {R_OUT}\n" + "\n".join(out.values()) + "\n")
else:
    df = pd.DataFrame({"det": ["nrs1"] * 288 + ["nrs2"] * 288, "wave": wave, **out})
    tag = os.environ.get("TAG", "")
    df.to_csv(f"{HERE}/digitised{tag}.csv.tmp", index=False)
    os.replace(f"{HERE}/digitised{tag}.csv.tmp", f"{HERE}/digitised{tag}.csv")
