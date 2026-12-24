"""Does the row step change the Stage 3 columns? Per visit: rms of (new - old) optspec (relative to flux), and the scatter of
32-column sums of the light curves about a transit+trend fit, old and new: the bin-level noise the step lowers."""
import sys
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/differences/column_error")
import numpy as np, colexcess as c
for v in sys.argv[1:]:
    res = []
    for run in ("old", "new"):
        d = c.build(v, run); d.t = d.t_int.mean(1); d.r1 = float(d.epf["r1"]) if "r1" in d.epf else None; d.mid = .5 * (d.lo + d.hi)
        g = v.split("_")[1]
        u = (d.wave > d.lo[0]) & (d.wave < (3.98 if g == "F322W2" else 4.95)) & (np.abs(d.F).sum(1) > 0) & np.isfinite(d.F).all(1)
        d.ld0 = [np.interp(np.median(d.wave[u]), d.mid, d.ld[:, q]) for q in (0, 1)]
        ref = float(d.epf["rp"]) ** 2; P, f0 = c.filt(d, ref)
        X = np.stack([f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-(d.r1 or 5) * (d.t - d.t0start)), 1 - f0], 1)
        H = np.eye(len(d.t)) - X @ np.linalg.pinv(X)
        F = d.F[u]; nb = 32; m = len(F) // nb * nb
        S = F[:m].reshape(-1, nb, F.shape[1]).sum(1); S = S / S.mean(1)[:, None]
        r = S @ H; sd = np.sqrt((r ** 2).sum(1) / (len(d.t) - 4))
        dep_sd = np.sqrt(((S @ P) ** 0).mean())  # placeholder
        # depth error of each 32-column sum from its own residuals (white), ppm, and the same from residuals after removing the
        # mean residual of all bins (the part common to all columns)
        com = r.mean(0)
        sdc = np.sqrt(((r - com) ** 2).sum(1) / (len(d.t) - 4))
        res.append((d.F[u], np.median(sd * np.sqrt(P @ P)) * 1e6, np.median(sdc * np.sqrt(P @ P)) * 1e6, u))
    a, b = res
    rel = (b[0] - a[0]) / a[0]
    print(f"{v:18s} optspec new-old: rms {np.sqrt((rel**2).mean())*1e3:.3f}e-3 of flux (mean-over-time per column); 32-col-bin depth noise: old {a[1]:.1f} new {b[1]:.1f} ppm ({100*(b[1]/a[1]-1):+.1f} %); same with the common residual removed: old {a[2]:.1f} new {b[2]:.1f}", flush=True)
