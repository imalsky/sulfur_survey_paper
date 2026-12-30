"""The record's fit decorrelated against trace position and width (ypos, ywidth). Its series are not published,
so ours (Stage 4 centroid_y, centroid_sy, same detector and visit) stand in. Fit (a) the record's model curve
and (b) the record's light curves, with and without the two terms, record orbit and record LD (free).
"""

import numpy as np
import pandas as pd

import lcfit as L

tr, dr, er, kr, mod = L.record()
ld_r, (t, d, e, k, ld_o, ex) = L.record_ld(), L.ours()
idx = np.abs(tr[:, None] - t[None, :]).argmin(axis=1)
assert np.abs(tr - t[idx]).max() * 86400 < 1.0
yp, yw = ex["centroid_y"][idx], ex["centroid_sy"][idx]
regs_r = ((yp - np.nanmedian(yp)), (yw - np.nanmedian(yw)))
regs_o = ((ex["centroid_y"] - np.nanmedian(ex["centroid_y"])), (ex["centroid_sy"] - np.nanmedian(ex["centroid_sy"])))
print("ypos rms px", np.nanstd(yp), "ywidth rms px", np.nanstd(yw))
pub = pd.read_csv(L.P + "records/published_spectra/pass_bar_references/WASP-39b/MIRI_LRS_Eureka_pinned.csv").iloc[:20]
dpub = pub["rp/rs"].to_numpy() ** 2 * 1e6
REC_ORB = dict(t0=59791.1120684 + 49 * 4.0552842, a=11.39, inc=87.7369)
F, Fo = L.Fitter(tr, orb=REC_ORB, per=4.0552842), L.Fitter(t)
rows = []
for i in range(20):
    km = kr[i] & np.isfinite(mod[i])
    ez = np.full_like(er[i], 1e-6) * np.nanmedian(mod[i])
    m0 = F.fit(mod[i], ez, km, ld_r[i], ld_free=True, ld_sigma=10.0)
    m1 = F.fit(mod[i], ez, km, ld_r[i], ld_free=True, ld_sigma=10.0, regs=regs_r)
    r0 = F.fit(dr[i], er[i], kr[i], ld_r[i], ld_free=True)
    r1 = F.fit(dr[i], er[i], kr[i], ld_r[i], ld_free=True, regs=regs_r)
    o0 = Fo.fit(d[i], e[i], k[i], ld_o[i])
    o1 = Fo.fit(d[i], e[i], k[i], ld_o[i], regs=regs_o)
    rms = lambda m: np.sqrt(np.mean(((mod[i][km] / np.nanmedian(mod[i][km])) - m["model"][km]) ** 2)) * 1e6
    rows.append(
        dict(
            ch=i,
            wave=pub.wave[i],
            pub=dpub[i],
            model=m0["depth"],
            model_rms=rms(m0),
            model_ypos=m1["depth"],
            model_ypos_rms=rms(m1),
            rec_litfree=r0["depth"],
            rec_litfree_ypos=r1["depth"],
            ours=o0["depth"],
            ours_ypos=o1["depth"],
        )
    )
    print(i, flush=True)
o = pd.DataFrame(rows)
o["model_ypos-pub"] = o.model_ypos - o.pub
o["rec_ypos-pub"] = o.rec_litfree_ypos - o.pub
o.to_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp3_ypos.csv", index=False)
pd.set_option("display.width", 250)
print(o.round(2).to_string())
