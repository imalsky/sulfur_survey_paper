"""WASP-107b F444W: which baseline (linear, as the record's epf; quadratic, as the Methods text) better matches the
published Eureka! spectrum's bin-to-bin shape? Uses the LSQ refits of records/.../nircam/out/w107_f444w_cases.csv
(their orbit, LD, clip, ypos, ywidth). Reports, after removing the best constant: rms and chi2 of ours - published,
and the correlation of (published - linear) with (quad - linear)."""
import numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/nircam"
c = pd.read_csv(f"{P}/out/w107_f444w_cases.csv"); b = pd.read_csv(f"{P}/bins_WASP-107b_F444W.csv")
dp, ep, eo = b.d_pub.values, b.e_pub.values, b.e_ours.values
w = 1 / (ep**2 + eo**2)
for k in ("base", "all_linear", "all_quad"):
    r = c[k].values - dp; m = np.sum(w * r) / np.sum(w); rr = r - m
    print(f"{k:11s}: offset {m:+6.1f}  rms after offset {np.sqrt(np.mean(rr**2)):6.1f}  chi2 {np.sum(w*rr**2):6.1f} (n {len(r)})")
q = c.all_quad.values - c.all_linear.values
x = dp - c.all_linear.values
print(f"quad - linear per bin: mean {q.mean():+.1f}, std {q.std():.1f}, slope {np.polyfit(b.wave, q, 1)[0]:+.1f} ppm/um")
A = np.vstack([np.ones_like(q), q]).T
coef, *_ = np.linalg.lstsq(A * np.sqrt(w)[:, None], x * np.sqrt(w), rcond=None)
cov = np.linalg.inv((A * w[:, None]).T @ A)
print(f"published - linear = a + f*(quad - linear): a {coef[0]:+.1f}, f {coef[1]:+.3f} +- {np.sqrt(cov[1,1]):.3f} (f=0 linear, f=1 quad; diag errors)")
print(f"corr(pub-lin, quad-lin) {np.corrcoef(x, q)[0,1]:+.3f}")
