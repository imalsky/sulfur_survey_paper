"""Figure white curves and ours refitted with the Table A1 Eureka! model (their orbit, their white u1/u2 fixed,
c0 + c1 t, free rp), and with our model. Is the figure the curve behind Table A1? Prints rp and depth."""
import sys
import numpy as np
for det, uA1 in (("nrs1", (0.130, 0.063)), ("nrs2", (0.143, 0.073))):
    sys.argv = ["x", det, "1", "40"]
    g = {}
    exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/wl_compare.py").read().split("log = open")[0], g)
    t, f = g["white"](g["fl"].lcfile(det))
    j, ok = g["match"](t)
    keep = ok & np.isfinite(f[j])
    T, A, B = g["tf"][keep], g["ff"][keep], f[j[keep]]
    fl = g["fl"]
    for lab, orb, u in (("ours", g["ORB"], g["U"]), ("tableA1", fl.TABLE_A1, np.array(uA1))):
        out = []
        for y in (A, B):
            lc = {"t": T, "flux": y[None, :], "err": np.full((1, len(T)), 2e-4)}
            v = fl.Fitter(lc, 0, u, orbit=orb).fit()
            out.append(v["rp"])
        print(f"{det} model={lab} u={np.round(u,3)}: fig rp {out[0]:.6f} ({out[0]**2*1e6:.1f}) ours rp {out[1]:.6f} ({out[1]**2*1e6:.1f}) fig-ours {(out[0]**2-out[1]**2)*1e6:+.1f} ppm")
