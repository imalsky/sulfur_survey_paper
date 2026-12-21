"""Rungs toward each paper's stated recipe on our Stage 4 pub light curves (least squares; base = rung 1 of base.py).

Paper values, each from a file on disk:
- HAT-P-12b SOSS, Heinke et al. 2026 Table A.1 (records/planet_papers/pdf/heinke.txt lines 1115-1160) and the
  record's fit_lcurves.py: t0 60115.447938, a/R* 11.69, b 0.258 (white fit, held per bin); per-bin LD fixed at
  ExoTiC-LD Stagger nearest node (ld_hatp12b.py); constant baseline only (mflux); every integration but 0 fitted.
- WASP-107b SOSS, Krishnamurthy et al. 2026 (krishnamurthy.txt lines 439-448, Table 1): T0 and b per order, a from
  0.0566 au and R* 0.67 Rsun; LD and depth free per (pixel) channel; no detrending; no integration removed.
- WASP-166b SOSS and G395M, Mayo et al. 2025 (mayo25.txt lines 3755-4035, Table 12): SOSS t0 60309.390933,
  i 87.78, a/R* 11.07; G395M t0 60325.72130, i 88.4 (rounded, note c), a/R* 11.57; u1, u2 free U(0, 1); c0, c1;
  G395M also ypos, ywidth.
- HAT-P-12b G395M, Crouzet et al. 2025 CASCADe (crouzet25.txt lines 355-372): a 0.037 au (R* 0.679 Rsun,
  Table A), i 88.9; first 5 integrations dropped; time quadratic + FWHM + row position; LD from ExoTETHyS (not
  reproducible here).
usage: rungs.py VISIT [VISIT ...]   (VISIT = target:det); writes rungs_<target>_<det>.csv and prints a log
"""
import glob
import sys

import h5py
import numpy as np
import pandas as pd

import mylib as M

AU_RS = 215.03215567  # au / R_sun (astropy constants)


def lcdata(t, d):
    f = glob.glob(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/{t}/{d}/Stage4_pub/S4_*/ap*/*LCData.h5")
    assert len(f) == 1
    return f[0]


def regs_pos_width(t, d):
    with h5py.File(lcdata(t, d)) as h:
        return [h["centroid_y"][()].astype(float), h["centroid_sy"][()].astype(float)]


def orbit(v, t0, a, inc, per=None):
    return dict(t0=t0, per=v["orbit"]["per"] if per is None else per, a=a, inc=inc)


def cases_for(t, d, v):
    c = {}
    if t == "HAT-P-12b_SOSS":
        ob = orbit(v, 60115.447938, 11.69, M.inc_from_b(11.69, 0.258), per=3.21305751)
        ld = np.load(f"{M.DIR}/ld_hatp12b_record_stagger.npy")
        c["orbit_paper"] = dict(orbit=ob)
        c["ld_record_stagger"] = dict(ld=ld)
        c["ld_free"] = dict(ld="free")
        c["no_slope"] = dict(slope=False)
        c["clip_record"] = dict(clip=[(0, 1)])
        c["orbit+ld"] = dict(orbit=ob, ld=ld)
        c["orbit+ld+no_slope"] = dict(orbit=ob, ld=ld, slope=False)
        c["all_record"] = dict(orbit=ob, ld=ld, slope=False, clip=[(0, 1)])
    elif t == "WASP-107b_SOSS":
        a = 0.0566 * AU_RS / 0.67
        b = {"order1": 0.1191, "order2": 0.1395}[d]
        t0 = {"order1": 2460107.50587072, "order2": 2460107.50585112}[d] - 2400000.5
        ob = orbit(v, t0, a, M.inc_from_b(a, b))
        clip = [(443, 444)]  # our near-zero-error integration only (soss_bar); they removed none
        c["orbit_paper"] = dict(orbit=ob)
        c["ld_free"] = dict(ld="free")
        c["no_slope"] = dict(slope=False)
        c["clip_none_but_443"] = dict(clip=clip)
        c["orbit+ld_free"] = dict(orbit=ob, ld="free")
        c["orbit+no_slope"] = dict(orbit=ob, slope=False)
        c["ld_free+no_slope"] = dict(ld="free", slope=False)
        c["all_paper"] = dict(orbit=ob, ld="free", slope=False, clip=clip)
    elif t == "WASP-166b_SOSS":
        ob = orbit(v, 60309.390933, 11.07, 87.78)
        c["orbit_paper"] = dict(orbit=ob)
        c["ld_free"] = dict(ld="free")
        c["orbit+ld_free"] = dict(orbit=ob, ld="free")
    elif t == "WASP-166b":
        ob = orbit(v, 60325.72130, 11.57, 88.4)
        pw = regs_pos_width(t, d)
        c["orbit_paper"] = dict(orbit=ob)
        c["ld_free"] = dict(ld="free")
        c["pos_width"] = dict(regs=pw)
        c["orbit+ld_free"] = dict(orbit=ob, ld="free")
        c["orbit+ld_free+pos_width"] = dict(orbit=ob, ld="free", regs=pw)
    elif t == "HAT-P-12b":
        a = 0.037 * AU_RS / 0.679
        ob = orbit(v, v["orbit"]["t0"], a, 88.9)
        pw = regs_pos_width(t, d)
        tt = v["time"] - v["time"].mean()
        c["orbit_paper"] = dict(orbit=ob)
        c["trim5"] = dict(clip=list(v["clip"]) + [(0, 5)])
        c["quad_pos_width"] = dict(regs=[tt**2] + pw)
        c["ld_free"] = dict(ld="free")
        c["orbit+trim5+quad_pos_width"] = dict(orbit=ob, clip=list(v["clip"]) + [(0, 5)], regs=[tt**2] + pw)
    return c


for key in sys.argv[1:]:
    t, d = key.split(":")
    v = M.load(t, d)
    base = v["d_lsq"]
    rows = [dict(case="base_lsq", offset=M.bar_offset(base, v), change=0.0, change_err=0.0, median_change=0.0)]
    print(f"== {t} {d}: table {v['offset_table']:+.1f}, lsq base {rows[0]['offset']:+.1f}", flush=True)
    perbin = {"wave": v["wave"], "base_lsq": base * M.PPM, "emcee": v["d_emcee"] * M.PPM, "pub": v["d_pub"] * M.PPM}
    for name, kw in cases_for(t, d, v).items():
        dn, uu = M.fit_all(v, **kw)
        m, e, med = M.delta(dn, base, v)
        r = dict(case=name, offset=M.bar_offset(dn, v), change=m, change_err=e, median_change=med)
        if isinstance(kw.get("ld"), str):
            r["n_u_at_bound"] = int(np.sum((uu <= 1e-4) | (uu >= 1 - 1e-4)))
            r["mean_u1"], r["mean_u2"] = float(uu[:, 0].mean()), float(uu[:, 1].mean())
        rows.append(r)
        perbin[name] = dn * M.PPM
        print(f"  {name:28s} offset {r['offset']:+7.1f}  change {m:+7.1f} +- {e:4.1f}  median change {med:+7.1f}"
              + (f"  u at bound {r['n_u_at_bound']} mean u {r['mean_u1']:.3f} {r['mean_u2']:.3f}" if "n_u_at_bound" in r else ""),
              flush=True)
    pd.DataFrame(rows).to_csv(f"{M.DIR}/rungs_{t}_{d}.csv", index=False)
    pd.DataFrame(perbin).to_csv(f"{M.DIR}/rungs_perbin_{t}_{d}.csv", index=False)
