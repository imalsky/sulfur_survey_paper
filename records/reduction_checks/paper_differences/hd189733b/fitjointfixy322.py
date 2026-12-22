"""With Zhang's y-position term (production SpecData centroid_y) in both recipes. Fixed-window copy (outfix322, arms of process_fix322.py; control s_eu_trace). Joint test, HD 189733b F322W2: Zhang et al. 2025's upstream steps (process_ap322.py arm s_sparta_5) fitted with
Zhang's stated fit recipe ("Zhang all" of records/.../f322w2_slope/s6_x_wave_all.py without the x, y terms and the
pinned bins, which moved the slope by +0.1 and -0.1 there): Stagger u1 fixed, u2 free; a/R* 8.884, b 0.66655; the
additive form (their eq. 1); their spot phases as a time window; start trim 879 integrations (30 min).
Arms fitted the same way: s_sparta_5 (Zhang-like), s_eu_9 (our reproduction, the control), s_eu_5, s_sparta_9.
Score: slope (fixed weights 1/sigma_bar) and the step at 3.05 um of each arm minus Zhang, and arm minus control.
Writes outap322/fitjoint.csv.

usage: fitjoint322.py [NWORK]
"""
import glob
import sys
from multiprocessing import get_context

import h5py
import numpy as np
import pandas as pd
import xarray as xr

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope"
sys.path.insert(0, H)
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from fitlib322 import ORBIT, PER, TIME_OFFSET, TOP, TRIM, Fitter, lcfile  # noqa: E402
from fit322 import stats  # noqa: E402

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/outfix322"
NWORK = int(sys.argv[1]) if len(sys.argv) > 1 else 4
ARMS = ["s_eu_trace", "s_sparta_fix", "s_eu_fix", "s_sparta_trace"]
A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
ORB_Z = {"t0": ORBIT["t0"], "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}
WIN_Z = (ORBIT["t0"] - 0.000519 * PER, ORBIT["t0"] + 0.00695 * PER)


def one(a):
    t, f, u, zhang, y = a
    e = np.full(len(f), np.std(np.diff(f)) / np.sqrt(2))
    if zhang:
        v = Fitter(t, f, e, u, orbit=ORB_Z, additive=True, ypos=y).fit(fit_u2=True)
    else:
        v = Fitter(t, f, e, u, ypos=y).fit()
    return v["rp"] ** 2 * 1e6


def main():
    segs = [np.load(f) for f in sorted(glob.glob(f"{O}/fix_seg*.npz"))]
    assert len(segs) == 14
    t = np.concatenate([s["time"] for s in segs]) - TIME_OFFSET
    cat = {k: np.concatenate([s[k] for s in segs]) for k in ARMS}
    with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/ap9_bg14/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
        ycen = h["centroid_y"][:]
    d = xr.open_dataset(lcfile("pub"))
    wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
    d.close()
    base = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{H}/logs/s2_ld.csv")
    u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
    sig, wmid = base.sigma_bar.values, 0.5 * (wlo + whi)
    keep_z = np.ones(len(t), bool)
    keep_z[:TRIM] = False
    keep_z &= ~((t >= WIN_Z[0]) & (t <= WIN_Z[1]))
    keep_o = np.ones(len(t), bool)
    keep_o[:TRIM] = False
    keep_o[6500:7201] = False
    jobs, labels = [], []
    for ib in range(len(wlo)):
        c = (wave >= wlo[ib]) & (wave < whi[ib])
        for k in ARMS:
            lc = np.nansum(cat[k][:, c], axis=1)
            for zh, keep, u in ((True, keep_z, u_stag[ib]), (False, keep_o, ldq[ib])):
                ok = keep & np.isfinite(lc)
                jobs.append((t[ok], lc[ok], u, zh, ycen[ok]))
                labels.append((ib, k, zh))
    with get_context("fork").Pool(NWORK) as p:
        dep = p.map(one, jobs)
    tab = pd.DataFrame({"wave": wmid})
    for (ib, k, zh), v in zip(labels, dep):
        tab.loc[ib, f"{k}_{'zrecipe' if zh else 'ours'}"] = v
    tab.to_csv(f"{O}/fitjoint_y.csv", index=False)
    rows = []
    for col in [c for c in tab.columns if c != "wave"]:
        sl, st = stats(wmid, tab[col].values - base.d_pub.values, sig)
        rows.append({"quantity": f"{col} - Zhang", "slope": sl, "step": st})
    for rec in ("zrecipe", "ours"):
        for k in ARMS[1:]:
            sl, st = stats(wmid, tab[f"{k}_{rec}"].values - tab[f"s_eu_trace_{rec}"].values, sig)
            rows.append({"quantity": f"{k} - s_eu_trace ({rec})", "slope": sl, "step": st})
    S = pd.DataFrame(rows)
    S.to_csv(f"{O}/fitjoint_y_summary.csv", index=False)
    print(S.round(2).to_string())


if __name__ == "__main__":
    main()
