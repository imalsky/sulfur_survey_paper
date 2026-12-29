"""Light of the NRS1 trace summed over rows in each reading pair, at several half-widths, before any ramp is fitted.

python widths.py VISIT SEGMENT    (Eureka! python, CRDS variables set, from the survey folder; unzips one raw file to /scratch)
Steps are row_test/rows.py's. Background: the median of the rows 10 or more from the trace; also the nearer rows of rows.py.
"""

import logging
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
from jwst.dq_init import DQInitStep
from jwst.linearity import LinearityStep
from jwst.refpix import RefPixStep
from jwst.saturation import SaturationStep
from jwst.superbias import SuperBiasStep

HERE, TMP = Path(__file__).resolve().parent, Path("/scratch/imalsky/sum_test")
WIDTHS = (0, 1, 2, 3, 4, 6, 8)  # rows each side of the centre row
CLIP = 8.0  # sigmas
FAR = 10
HOT = 0.03  # a pixel whose rate changes along the ramp by more than this part of its column's light, beyond its row's usual change, is left out
BLOCK = 32  # columns summed together


def take(z, rows):
    return np.take_along_axis(z, np.broadcast_to(rows, (len(z), *rows.shape)), 1)


def main():
    warnings.simplefilter("ignore")
    logging.disable(logging.CRITICAL)
    visit, seg = sys.argv[1:3]
    src = next(Path(f"data/inhouse_reductions/{visit}/uncal").glob(f"*seg{int(seg):03d}_nrs1_uncal.fits.zst"))
    TMP.mkdir(exist_ok=True)
    fits = TMP / src.name.removesuffix(".zst")
    subprocess.run(["zstd", "-d", "-q", "-f", str(src), "-o", str(fits)], check=True)
    m = DQInitStep.call(str(fits))
    for step in (SaturationStep, SuperBiasStep, RefPixStep, LinearityStep):
        m = step.call(m)
    lin, pdq = np.array(m.data, np.float32), np.array(m.pixeldq & 1 > 0)
    n0, t = m.meta.exposure.integration_start, np.asarray(m.int_times["int_mid_BJD_TDB"])
    t = t if len(t) == len(lin) else t[n0 - 1 : n0 - 1 + len(lin)]
    m.close()
    fits.unlink()
    old = [np.load(HERE.parent / f"row_test/{visit}_{k}.npz") for k in (1, 2, 3)]
    row, good = old[0]["row"], np.all([i["good"] for i in old], 0)
    n, groups, ny, nx = lin.shape
    off = np.arange(-8, 9)[:, None]
    inside = (row + off >= 0) & (row + off < ny)
    ai = np.clip(row + off, 0, ny - 1)
    dy = np.abs(np.arange(ny)[:, None] - row)
    near = row + np.r_[-12:-6, 7:13][:, None]
    near = np.clip(np.where((near < 0) | (near > ny - 1), 2 * row - near, near), 0, ny - 1)
    far = np.where((dy >= FAR) & np.logical_not(pdq), 1.0, np.nan)
    cut = take(pdq[None], ai)[0] | np.logical_not(inside)
    d = np.stack([np.nanmedian(lin[:, j + 1] - lin[:, j], 0) for j in range(groups - 1)])  # [pair, row, column]
    d = take(d - np.nanmedian(d * far, 1)[:, None], ai)
    turn = (d[1:6].mean(0) - d[-6:].mean(0)) / d.mean(0)[4:13].sum(0)
    usual = np.stack([np.nanmedian(np.where(good, turn, np.nan)[:, max(0, c - 40) : c + 40], 1) for c in range(nx)], 1)
    hot = np.abs(turn - usual) > HOT
    cut |= hot
    sets = [good & (np.arange(nx) // BLOCK == b) for b in range(nx // BLOCK)]
    out = np.zeros((2, n, groups - 1, len(WIDTHS), len(sets)), np.float32)
    for j in range(groups - 1):
        z = lin[:, j + 1] - lin[:, j]
        for b, back in enumerate((np.nanmedian(z * far, 1), np.median(take(z, near), 1))):
            y = take(z, ai) - back[:, None]
            med = np.median(y, 0)
            dev = np.abs(y - med)
            y = np.where(dev > CLIP * 1.4826 * np.median(dev, 0), med, y)
            y[:, cut] = 0
            for w, h in enumerate(WIDTHS):
                s = y[:, 8 - h : 9 + h].sum(1)
                out[b, :, j, w] = np.stack([s[:, c].sum(1) for c in sets], 1)
    np.savez(HERE / f"{visit}_{seg}.npz", t=t, out=out, hot=hot, count=[c.sum() for c in sets], good=good)
    print(visit, seg, lin.shape, "good columns", good.sum(), "hot pixels left out", int((hot & good).sum()), "within 4 rows", int((hot & good)[4:13].sum()), flush=True)


if __name__ == "__main__":
    main()
