"""Light of each reading pair of a raw near-infrared visit, by detector column.

usage, from the survey folder: python pairs.py VISIT DETECTOR PROCESSES FOLDER   (Eureka! python, CRDS variables set). FOLDER holds unzipped raw files
The raw ramps go through jwst's saturation, superbias, reference pixel and linearity steps; both are saved, with and
without the last one.
"""

import glob, os, sys, numpy as np
from multiprocessing import Pool

V, DET, NP = sys.argv[1], sys.argv[2], int(sys.argv[3])
RAW, OUT = sys.argv[4], os.path.dirname(os.path.abspath(__file__)) + "/"


def one(f):
    """Light per integration, reading pair and column of one raw file."""
    import logging, warnings

    warnings.simplefilter("ignore")
    logging.disable(logging.CRITICAL)
    from jwst.dq_init import DQInitStep
    from jwst.saturation import SaturationStep
    from jwst.superbias import SuperBiasStep
    from jwst.refpix import RefPixStep
    from jwst.linearity import LinearityStep

    m = DQInitStep.call(f)
    m = SaturationStep.call(m)
    m = SuperBiasStep.call(m)
    m = RefPixStep.call(m)
    raw = np.array(m.data, np.float32)
    sat = np.array(m.groupdq & 2 > 0)
    m = LinearityStep.call(m)
    lin = np.array(m.data, np.float32)
    n0 = m.meta.exposure.integration_start
    t = m.int_times["int_mid_BJD_TDB"] if m.int_times is not None else None
    ref = (m.meta.ref_file.linearity.name, m.meta.ref_file.superbias.name)
    pdq = np.array(m.pixeldq & 1 > 0)
    m.close()
    del m
    if t is not None:
        t = np.asarray(t)[:] if len(t) == len(lin) else np.asarray(t)[n0 - 1 : n0 - 1 + len(lin)]
    ny, nx = lin.shape[2:]
    im = np.nanmedian(lin[:40, -1] - lin[:40, 0], 0)
    im[pdq] = np.nan
    x0 = np.arange(nx)
    yc = np.full(nx, np.nan)
    prof = np.nan_to_num(im)
    yy = np.arange(ny)
    if DET.startswith("nrs"):
        col = np.nansum(prof, 0)
        g = col > 0.15 * np.nanpercentile(col, 95)
        g &= (x0 > 5) & (x0 < nx - 5)
        c = (prof * yy[:, None])[4:-4].sum(0) / prof[4:-4].sum(0)
        pk = np.argmax(prof[2:-2], 0) + 2.0
        q = np.polyfit(x0[g], pk[g], 2)
        q = np.polyfit(x0[g][abs(pk[g] - np.polyval(q, x0[g])) < 2], pk[g][abs(pk[g] - np.polyval(q, x0[g])) < 2], 2)
        yc = np.polyval(q, x0)
        half, gap = 4, 7
    else:
        r = int(np.argmax(np.nanmedian(im[4:-4, 600:1700], 1)) + 4)
        yc[:] = r
        col = np.nansum(prof[r - 4 : r + 5], 0)
        g = col > 0.15 * np.nanpercentile(col, 95)
        g &= (x0 > 5) & (x0 < nx - 5)
        half, gap = 5, 14
    r = np.round(yc).astype(int)
    ai = np.clip(r[None] + np.arange(-half, half + 1)[:, None], 0, ny - 1)
    if DET.startswith("nrs"):
        bo = np.r_[-12:-6, 7:13]
        bi = r[None] + bo[:, None]
        bi = np.where((bi < 0) | (bi > ny - 1), 2 * r[None] - bi, bi)
        bi = np.clip(bi, 0, ny - 1)
    else:
        rows = np.array([y for y in range(4, ny) if abs(y - r[0]) >= gap])
        rows = rows[np.argsort(abs(rows - r[0]))][:40]
        bi = np.repeat(rows[:, None], nx, 1)
    pick = lambda z, i: np.take_along_axis(z, np.broadcast_to(i[None], (len(z),) + i.shape), 1)
    satc = np.take_along_axis(sat.any(axis=(0, 1)), ai, 0).any(0)
    g &= np.logical_not(satc)
    badp = np.take_along_axis(pdq, ai, 0)
    res = {}
    for k, a in (("lin", lin), ("raw", raw)):
        N, G = a.shape[0], a.shape[1] - 1
        w = np.empty((N, G, nx), np.float32)
        for j in range(G):
            z = a[:, j + 1] - a[:, j]
            y = pick(z, ai) - np.median(pick(z, bi), axis=1)[:, None]
            med = np.median(y, 0)
            r0 = np.abs(y - med)
            sg = 1.4826 * np.median(r0, 0)
            y = np.where(r0 > 8 * sg, med, y)
            y = np.where(badp[None], 0, y)
            w[:, j] = y.sum(1)
        res[k] = w
    dy = yy[:, None] - r[None]
    ap = (abs(dy) <= half) & g
    pk = np.nanmax(np.where(ap, np.nanmedian(lin, 0), np.nan), axis=1)
    lev = np.nanmedian(np.where(g, pk, np.nan), 1)
    print(
        os.path.basename(f),
        lin.shape,
        "row",
        yc[nx // 2].round(1),
        "columns",
        int(g.sum()),
        "of saturated",
        int(satc.sum()),
        ref,
        "level",
        lev.round(),
        flush=True,
    )
    return (
        n0,
        t,
        res["lin"],
        res["raw"],
        lev,
        g,
        np.nanmax(
            np.take_along_axis(np.nanmedian(lin, 0), np.broadcast_to(ai[None], (lin.shape[1],) + ai.shape), 1), 1
        ),
    )


if __name__ == "__main__":
    fs = sorted(glob.glob(f"{RAW}/*{DET}_uncal.fits"))
    with Pool(NP, maxtasksperchild=1) as q:
        R = sorted(q.map(one, fs, chunksize=1), key=lambda r: r[0])
    np.savez(
        OUT + f"{V}_{DET}.npz",
        t=np.concatenate([r[1] for r in R]) if R[0][1] is not None else np.array([]),
        n0=[r[0] for r in R],
        lin=np.concatenate([r[2] for r in R]),
        raw=np.concatenate([r[3] for r in R]),
        level=np.median([r[4] for r in R], 0),
        good=np.all([r[5] for r in R], 0),
        peak=np.median([r[6] for r in R], 0),
    )
    print("saved", V, DET)
