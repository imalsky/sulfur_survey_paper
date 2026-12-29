"""Light of each detector row around the NRS1 trace, by integration, quarter of the ramp and column.

python rows.py VISIT SEGMENT    (Eureka! python, CRDS variables set, from the survey folder; unzips one raw file to /scratch)
The steps and the background are nir_ramps.py's.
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

HERE, TMP = Path(__file__).resolve().parent, Path("/scratch/imalsky/row_test")
HALF = 4
CLIP = 8.0  # sigmas, nir_ramps.py's
MEAN = 20  # integrations in a mean ramp


def blocks(pairs):
    """The first and second half of the pairs, each cut in two."""
    a, b = np.array_split(np.arange(pairs), 2)
    return [*np.array_split(a, 2), *np.array_split(b, 2)]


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
    lin, sat, bad = np.array(m.data, np.float32), np.array(m.groupdq & 2 > 0).any((0, 1)), np.array(m.pixeldq & 1 > 0)
    n0, t = m.meta.exposure.integration_start, np.asarray(m.int_times["int_mid_BJD_TDB"])
    t = t if len(t) == len(lin) else t[n0 - 1 : n0 - 1 + len(lin)]
    m.close()
    fits.unlink()
    n, groups, ny, nx = lin.shape
    im = np.nanmedian(lin[:40, -1] - lin[:40, 0], 0)
    im[bad] = np.nan
    prof, x0 = np.nan_to_num(im), np.arange(nx)
    col = prof.sum(0)
    good = (col > 0.15 * np.nanpercentile(col, 95)) & (x0 > 5) & (x0 < nx - 5)
    near = np.argmax(prof[2:-2], 0) + 2
    w = np.stack([np.take_along_axis(prof, np.clip(near + k, 0, ny - 1)[None], 0)[0] for k in (-2, -1, 0, 1, 2)])
    centre = near + (np.arange(-2, 3)[:, None] * w).sum(0) / w.sum(0)  # light-weighted, so a pixel's class is its true distance
    q = np.polyfit(x0[good], centre[good], 3)
    for _ in range(3):
        r = abs(centre - np.polyval(q, x0))
        q = np.polyfit(x0[good & (r < 0.5)], centre[good & (r < 0.5)], 3)
    yc = np.polyval(q, x0)
    row = np.round(yc).astype(int)
    ai = np.clip(row + np.arange(-HALF, HALF + 1)[:, None], 0, ny - 1)
    bi = row + np.r_[-12:-6, 7:13][:, None]
    bi = np.clip(np.where((bi < 0) | (bi > ny - 1), 2 * row - bi, bi), 0, ny - 1)
    good &= np.logical_not(np.take_along_axis(sat, ai, 0).any(0))
    badp = np.take_along_axis(bad, ai, 0)
    k = n // MEAN
    out, ramp, clipped = np.zeros((n, 4, 2 * HALF + 1, nx), np.float32), [], 0
    for b, js in enumerate(blocks(groups - 1)):
        for j in js:
            z = lin[:, j + 1] - lin[:, j]
            y = take(z, ai) - np.median(take(z, bi), axis=1)[:, None]
            med = np.median(y, 0)
            dev = np.abs(y - med)
            hit = dev > CLIP * 1.4826 * np.median(dev, 0)
            clipped += hit.sum()
            y = np.where(hit, med, y)
            y[:, badp] = 0
            out[:, b] += y
            ramp.append(y[: k * MEAN].reshape(k, MEAN, *y.shape[1:]).mean(1))
    level = np.take_along_axis(np.nanmedian(lin, 0), np.broadcast_to(ai, (groups, *ai.shape)), 1)
    np.savez(HERE / f"{visit}_{seg}.npz", t=t, out=out, ramp=np.stack(ramp, 1), t_ramp=t[: k * MEAN].reshape(k, MEAN).mean(1), yc=yc, row=row, good=good, bad=badp, level=level, n0=n0)
    print(visit, seg, lin.shape, "good columns", good.sum(), "clipped", clipped / (n * (groups - 1) * ai.size), "centre", yc[[600, 1000, 1500, 2000]].round(2), flush=True)


if __name__ == "__main__":
    main()
