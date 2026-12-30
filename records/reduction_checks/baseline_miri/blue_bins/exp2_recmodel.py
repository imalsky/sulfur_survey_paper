"""What depth does the record's own best-fit model curve (model_XXXX in its light-curve file) hold, and which of
its parts differ from our fit of the same light curves? Fit the model curve with our family (tiny errors), with
the record's orbit and LD and with ours; then size orbit, ramp prior and trim on the record LCs.
"""

import numpy as np
import pandas as pd

import lcfit as L

tr, dr, er, kr, mod = L.record()
ld_r, t, d, e, k, ld_o, extra = (L.record_ld(), *L.ours())
pub = pd.read_csv(L.P + "records/published_spectra/pass_bar_references/WASP-39b/MIRI_LRS_Eureka_pinned.csv").iloc[:20]
dpub = pub["rp/rs"].to_numpy() ** 2 * 1e6
REC_ORB = dict(t0=59791.1120684 + 49 * 4.0552842, a=11.39, inc=87.7369)  # record epf, carried 49 periods
Fr, Fr_lit = L.Fitter(tr), L.Fitter(tr, orb=REC_ORB, per=4.0552842)
Fo_lit = L.Fitter(t, orb=REC_ORB, per=4.0552842)
rows = []
for i in range(20):
    km = kr[i] & np.isfinite(mod[i])
    ez = np.full_like(er[i], 1e-6) * np.nanmedian(mod[i])
    m_lit = Fr_lit.fit(mod[i], ez, km, ld_r[i], ld_free=True, ld_sigma=10.0)  # model curve, free LD
    m_ours = Fr.fit(mod[i], ez, km, ld_o[i])
    rm = mod[i][km] / np.nanmedian(mod[i][km])
    resid_lit = (rm - m_lit["model"][km]) * 1e6
    lit = Fr_lit.fit(dr[i], er[i], kr[i], ld_r[i])
    lit_free = Fr_lit.fit(dr[i], er[i], kr[i], ld_r[i], ld_free=True)
    ours_lit = Fo_lit.fit(d[i], e[i], k[i], ld_o[i])
    rows.append(
        dict(
            ch=i,
            wave=pub.wave[i],
            pub=dpub[i],
            model_litfree=m_lit["depth"],
            model_rms_resid_ppm=np.sqrt(np.mean(resid_lit**2)),
            model_u1=m_lit["x"][3],
            model_u2=m_lit["x"][4],
            model_r1=m_lit["r1"],
            model_r0=m_lit["r0"],
            model_ours=m_ours["depth"],
            rec_lit=lit["depth"],
            rec_litfree=lit_free["depth"],
            ours_lit=ours_lit["depth"],
        )
    )
    print(i, flush=True)
o = pd.DataFrame(rows)
o.to_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp2_recmodel.csv", index=False)
pd.set_option("display.width", 250)
print(o.round(3).to_string())
