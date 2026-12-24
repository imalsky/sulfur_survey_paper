"""Median coefficient difference per visit: free-fit (c) minus ours, paper minus ours; and the wavelength trend of each (per 1 um). Writes out/ld_coeffs.csv"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import ldfit as LF
rows = []
for V in sys.argv[1:]:
    vis = LF.Visit(V); w = vis.lc["edges"].mean(1); a = vis.fit_all(); rp_a = np.array([r["rp"] for r in a])
    c = vis.fit_all(free=True, rp0=rp_a); uc = np.array([LF.q_to_u(r["q1"], r["q2"]) for r in c]); ours = vis.u_ours
    U = LF.theirs(V, vis); row = dict(visit=V)
    for tag, u in (("free", uc), ("paper", U)):
        if u is None: continue
        for j, n in enumerate(("u1", "u2")):
            dd = u[:, j] - ours[:, j]; row[f"{tag}_d{n}_median"] = np.median(dd); row[f"{tag}_d{n}_per_um"] = np.polyfit(w, dd, 1)[0]
        ssum = (u.sum(1) - ours.sum(1)); row[f"{tag}_d_u1plusu2_median"] = np.median(ssum)
    rows.append(row); print(row, flush=True)
pd.DataFrame(rows).to_csv(f"out/ld_coeffs_{sys.argv[1]}.csv", index=False)
