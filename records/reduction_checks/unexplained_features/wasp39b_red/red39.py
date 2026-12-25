"""WASP-39b MIRI: does the drop past 10 um depend on which readings of the ramp are used? Same for the four other visits. Sky taken off."""
import contextlib, io, sys
import numpy as np
base = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/unexplained_features/miri_rows/groups_depth.py").read().split("\nap = z[")[0]
def slope(a, g0, g1): g = np.arange(g0, g1); return np.einsum("ig...,g->i...", a[:, g0:g1], (g - g.mean()) / ((g - g.mean())**2).sum())
for V in ("WASP-39b", "HAT-P-12b", "WASP-107b", "WASP-80b"):
    sys.argv = ["x", V]
    with contextlib.redirect_stdout(io.StringIO()): exec(base)
    pix = z["pix"].astype(float); bg = z["bg"].astype(float); ng = pix.shape[1]; sm = pix.sum(-1) / (8 if np.nanmedian(pix[:, -1, 10, 6]) > 1e6 else 1); q = [np.nanmedian(pix[:, -1, 10]), np.nanmedian(bg[:, -1, 10])]
    cuts = [(1, ng - 1), (1, ng // 4), (ng // 4, ng // 2), (ng // 2, 3 * ng // 4), (3 * ng // 4, ng - 1)]
    print(V, ng, "readings; bands 8-9, 9-10, 10-11 um: depth ppm (err)")
    for g0, g1 in cuts:
        P_, G = slope(pix, g0, g1), slope(bg, g0, g1); o = []
        for lo, hi in ((8, 9), (9, 10), (10, 10.55), (10.55, 11.5)):
            b = (wb >= lo) & (wb < hi); s_ = P_[:, b, 2:11]; y = np.nansum(s_, (1, 2)); y = np.where(np.abs(y / np.nanmedian(y) - 1) < .1, y, np.nan); v = depth(y); o.append((round(v[0]), round(v[1])))
        print("   readings", g0, "to", g1, o, "10-10.55 less 9-10:", o[2][0] - o[1][0], "+-", round(np.hypot(o[2][1], o[1][1])))
