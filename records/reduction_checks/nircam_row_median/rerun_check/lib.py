"""Refits of the NIRCam Stage 4 pub light curves (new run and the run before the full rerun) with a chosen orbit, limb
darkening and trim, the pass bar's own offset. Reads only. Uses the committed driver code for settings and trims."""
import glob, json, subprocess, sys
import numpy as np, pandas as pd, h5py
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
import compare as C, reduce as R
from least_squares_fit import fit_light_curve
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"

def topdir(t): return C.topdir_of(t)

def old_topdir(t):
    d = sorted(glob.glob(f"{P}/data/inhouse_reductions/{t}/superseded_*"))
    d = [x for x in d if glob.glob(x + "/nrcalong/Stage4_pub/S4_*/*/*_LCData.h5")]
    return d[0]  # the earliest folder that holds Stage 4 pub files = the products before the rerun

def old_orbit_record(t):
    return json.loads(subprocess.run(["git", "-C", P, "show", f"d5ed2f0b^:data/inhouse_reductions/{t}/orbit.json"],
                                     capture_output=True, text=True, check=True).stdout)

def lcpath(top, variant="pub"):
    f = glob.glob(f"{top}/nrcalong/Stage4_{variant}/S4_*/*/*_LCData.h5")
    assert len(f) == 1, f
    return f[0]

def load(top, variant="pub"):
    with h5py.File(lcpath(top, variant), "r") as h:
        t, flux, err, ld = (np.asarray(h[k][:], float) for k in ("time", "data", "err", "exotic-ld_quad"))
        mask = np.asarray(h["mask"][:]) != 0
        y, sy = np.asarray(h["centroid_y"][:], float), np.asarray(h["centroid_sy"][:], float)
    edges = np.atleast_2d(np.loadtxt(f"{top}/nrcalong/bins_{variant}.txt"))
    return dict(t=t, flux=flux, err=err, ld=ld, mask=mask, y=y, sy=sy, edges=edges)

def orbit_of(rec, det="nrcalong", per=None):
    o = rec["detectors"][det]
    return {"t0": o["t0_bmjd"], "a": o["a_rs"], "inc": o["inc"]}

def fit_all(s, lc, orbit, per, u=None, clip=None, kept=None, ypos=False, ywidth=False):
    """Pass-bar-style LSQ fit of every channel. orbit: t0 (BMJD), a, inc. clip: list of (a,b) integration ranges removed
    in addition to nothing else (replaces the driver's kept mask) when given."""
    t = lc["t"]
    if kept is None: kept = np.ones(t.size, bool)
    if clip is not None:
        for a, b in clip: kept[a:b] = False
    held = dict(orbit, per=per)
    rows = []
    for ch in range(len(lc["flux"])):
        good = kept & np.logical_not(lc["mask"][ch]) & np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch]) & (lc["err"][ch] > 0)
        uu = lc["ld"][ch] if u is None else u[ch]
        rp, e, sc = fit_light_curve(t[good], lc["flux"][ch][good], lc["err"][ch][good], held, uu, [])
        rows.append(dict(ch=ch, rp=rp, err_lo=e, err_hi=e, scatter_mult=sc))
    return pd.DataFrame(rows).assign(wave_low=lc["edges"][:, 0], wave_hig=lc["edges"][:, 1])

def driver_kept(s, top, t):
    from pathlib import Path
    top = Path(top)
    return R.removed_ranges(s, top, t)[1]

def bar(fits, s, band=None):
    g = C.group_bar(fits, "nrcalong", s["pub_file"], s["fit_band_um"] if band is None else band)
    return g
