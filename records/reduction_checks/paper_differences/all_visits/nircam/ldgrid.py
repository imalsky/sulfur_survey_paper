"""(d) grid: chi2 (errors inflated by the (a) per-channel scatter) of every channel with the LD held at ours + (du1, du2); rp, line (and ramp) free.
Usage: ldgrid.py VISIT -> out/ldgrid_<VISIT>.npz"""
import sys, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import ldfit as LF
V = sys.argv[1]; vis = LF.Visit(V)
a = vis.fit_all(); scat = np.array([r["scat"] for r in a]); rp_a = np.array([r["rp"] for r in a])
steps = np.arange(-2, 3) * 0.05
G = np.zeros((5, 5)); per = np.zeros((5, 5, vis.nch))
for i, d1 in enumerate(steps):
    for j, d2 in enumerate(steps):
        U = vis.u_ours + np.array([d1, d2])
        rows = vis.fit_all(U=U, rp0=rp_a)
        per[i, j] = [r["chi2"] / s ** 2 for r, s in zip(rows, scat)]; G[i, j] = per[i, j].sum()
    print(V, d1, G[i].round(1), flush=True)
np.savez(f"out/ldgrid_{V}.npz", steps=steps, G=G, per=per, scat=scat)
