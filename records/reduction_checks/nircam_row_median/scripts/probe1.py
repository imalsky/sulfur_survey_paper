"""Stage 1 probe of the inverse-linearity injector: 60 in-transit integrations of one raw segment, run through the
production Stage 1 twice (as downloaded, and injected by s12inj2.inject with set inj2's model). Compares, per pixel
of the aperture rows, the rate difference with the intended linear deficit u dep star, and the model star with the
pipeline's own rate above the per-column background line.
usage: probe1.py TARGET UNCAL NCORES"""
import glob
import os
import shutil
import sys

import batman
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import P, R  # noqa: E402
import s12inj3 as S  # noqa: E402

T, UNC, NC = (sys.argv[1:4] + ["", "", "1"])[:3]
NC = int(NC)
SET = os.environ.get("SET", "inj2")
W = f"{R}/probe/work"
NINT = 60


def cut(dst):
    from jwst import datamodels
    m = datamodels.open(UNC)
    s0 = m.meta.exposure.integration_start
    p = m.copy()
    p.data = m.data[:NINT].copy()
    if getattr(p, "zeroframe", None) is not None and p.zeroframe.size:
        p.zeroframe = m.zeroframe[:NINT].copy()
    p.int_times = m.int_times[:NINT].copy()
    p.meta.exposure.integration_end = s0 + NINT - 1
    fn = f"{dst}/" + os.path.basename(UNC).replace("_nrcalong_uncal", "p1_nrcalong_uncal")
    p.meta.filename = os.path.basename(fn)
    p.save(fn)
    m.close()
    return fn


def stage1(top):
    from eureka.S1_detector_processing.s1_process import rampfitJWST
    s1 = open(glob.glob(f"{P}/data/inhouse_reductions/{T}/ecf/nrcalong/s1/S1_*.ecf")[0]).read()
    t = S.setkey(s1, "topdir", top + "/")
    t = S.setkey(t, "inputdir", "uncal/")
    t = S.setkey(t, "outputdir", "Stage1/")
    t = S.setkey(t, "maximum_cores", f"'{NC}'")
    t = S.setkey(t, "ncpu", str(NC))
    os.makedirs(f"{top}/ecf1", exist_ok=True)
    open(f"{top}/ecf1/S1_row.ecf", "w").write(t)
    rampfitJWST("row", ecf_path=f"{top}/ecf1/")
    return glob.glob(f"{top}/Stage1/S1_*/*rateints.fits")[0]


def main():
    if os.path.exists(W):
        shutil.rmtree(W)
    rates = {}
    for arm in ("A", "B"):
        os.makedirs(f"{W}/{arm}/uncal")
        fn = cut(f"{W}/{arm}/uncal")
        if arm == "B":
            S.inject(fn, T, SET, {})
        rates[arm] = stage1(f"{W}/{arm}")
    A = fits.getdata(rates["A"], "SCI").astype(float)
    B = fits.getdata(rates["B"], "SCI").astype(float)
    with fits.open(UNC) as h:
        t = np.array(h["INT_TIMES"].data["int_mid_BJD_TDB"][:NINT], dtype=np.float64)
    p = S.transit_params(T)
    u = (1 - batman.TransitModel(p, t).light_curve(p)) / p.rp**2
    M = np.load(f"{R}/{T}/inj_{SET}_model.npz")
    star, dep = M["star"], M["dep_ppm"] * 1e-6
    x, w, yc, bg_hw, _, _ = S.prod_info(T)
    rows = np.arange(star.shape[0])
    ap = np.abs(rows - yc) <= 5
    E = u[:, None, None] * dep[None, None, :] * star[None]
    dR = A - B
    xs = np.array(x)
    order = np.argsort(w)
    groups = np.array_split(order, 12)
    print("u range", u.min(), u.max())
    print("group  wave  sum(dR)/sum(E)  star_model/pipeline_star(out of real transit corrected)")
    # pipeline star rate: median over integrations of A minus the per-column line of rows beyond bg_hw
    Am = np.nanmedian(A, axis=0)
    sel0 = (rows >= 5) & (np.abs(rows - yc) > bg_hw)
    Xd = np.vstack([np.ones(len(rows)), rows - 32.0]).T
    bgl = np.zeros_like(Am)
    for c in range(Am.shape[1]):
        ok = sel0 & np.isfinite(Am[:, c])
        if ok.sum() > 5:
            bgl[:, c] = Xd @ np.linalg.lstsq(Xd[ok], Am[ok, c], rcond=None)[0]
    pstar = Am - bgl
    for k, g in enumerate(groups):
        cols = xs[g]
        a = dR[:, ap][:, :, cols]
        e = E[:, ap][:, :, cols]
        ok = np.isfinite(a) & np.isfinite(e)
        r1 = np.sum(a[ok]) / np.sum(e[ok])
        s_m = star[ap][:, cols]
        s_p = pstar[ap][:, cols]
        ok2 = np.isfinite(s_p)
        print(k, round(float(np.mean(w[g])), 2), round(float(r1), 5), round(float(np.sum(s_m[ok2]) / np.sum(s_p[ok2])), 5))


if __name__ == "__main__":
    main()
