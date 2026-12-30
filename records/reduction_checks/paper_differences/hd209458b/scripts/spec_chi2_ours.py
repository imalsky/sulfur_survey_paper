"""Scatter of F444W spectra about a smooth shape, each with its own error bars: chi2/(n - 2) about
a * model + b, the model being Xue's 'bestfit' column (their retrieval best fit) interpolated to the bin centres.
Spectra: Xue Eureka! and SPARTA (their bins), our production emcee (pinned bins), and the fit_recipe.py labels
given (pinned bins). usage: spec_chi2_ours.py JSONL LABEL ..."""
import json, sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl
from scipy.stats import chi2 as C2
a = np.genfromtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10557924/spectra_final.csv", delimiter=",", skip_header=2)
s0, s1, dE, eE, bf, t0, t1, dS, eS = a.T
sel = s0 >= 4.0 - 1e-9
wx = 0.5 * (s0 + s1)[sel]
model_w, model = wx, bf[sel] * 1e6
z, d_pub, e_pub = fl.reference()
wp = z["wave"].to_numpy()
def stat(name, w, d, e):
    m = np.interp(w, model_w, model)
    A = np.column_stack([m, np.ones_like(m)]) / e[:, None]
    coef, *_ = np.linalg.lstsq(A, d / e, rcond=None)
    r = (d - np.column_stack([m, np.ones_like(m)]) @ coef) / e
    dof = len(d) - 2
    c = np.sum(r**2)
    print(f"{name:28s} n {len(d)} chi2/dof {c/dof:.3f}  P(chi2 <= this) {C2.cdf(c, dof):.4f}  implied error scale sqrt(chi2/dof) {np.sqrt(c/dof):.3f}  median err {np.median(e):.1f}")
stat("Xue Eureka! (table)", wx, dE[sel] * 1e4, eE[sel] * 1e4)
stat("Xue SPARTA (table)", 0.5 * (t0 + t1)[sel], dS[sel] * 1e4, eS[sel] * 1e4)
stat("Xue Eureka! pinned copy", wp, d_pub, e_pub)
pr = fl.production()
stat("ours production emcee", wp, (pr["rp"].to_numpy()**2) * 1e6, pr["e_ppm"].to_numpy())
rows = [json.loads(x) for x in open(sys.argv[1])]
for lab in sys.argv[2:]:
    r = {x["ch"]: x for x in rows if x["label"] == lab}
    ch = sorted(r)
    if len(ch) < 25:
        print(f"{lab}: only {len(ch)} channels"); continue
    stat(lab, wp[ch], np.array([r[c]["depth_ppm"] for c in ch]), np.array([r[c]["e_ppm"] for c in ch]))
