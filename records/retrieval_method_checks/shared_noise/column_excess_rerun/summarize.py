"""Collect out/*.json into results.csv and print the tables."""
import csv, json, numpy as np
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/differences/column_error/"
V = ["HD189733b_F322W2", "HD189733b_F444W", "HD209458b_F322W2", "HD209458b_F444W", "WASP-80b_F322W2", "WASP-80b_F444W",
     "WASP-107b_F322W2", "WASP-107b_F444W", "GJ3470b_F322W2", "GJ3470b_F444W", "WASP-39b_F322W2"]
NOTES = {"HD189733b_F322W2": 98, "HD209458b_F322W2": 56, "HD189733b_F444W": 91, "HD209458b_F444W": 56}  # ppm quoted in notes.md
HAVE_VERBATIM = {"HD189733b_F322W2": 0.42, "HD209458b_F322W2": 0.37, "HD189733b_F444W": 0.38, "HD209458b_F444W": 0.40}
J = lambda v, r: json.load(open(OUT + f"out/{v}_{r}.json"))
sig = lambda x: 0.5 * (x["frac_hi"] - x["frac_lo"])
rows, pulls = [], []
print("visit | old A | new A | new B | new C | even/odd A (new) | lag1 real,fake | pull of new A from 0.0039 | A noise old->new ppm2")
for v in V:
    o, n = J(v, "old"), J(v, "new")
    ao, an = o["A"], n["A"]
    eo = n["even_odd_halfwindow"]
    pull = (an["frac"] - 0.0039) / sig(an)
    pulls.append(pull)
    print(f"{v:17s} {ao['frac']*100:+.2f}+-{sig(ao)*100:.2f} | {an['frac']*100:+.2f}+-{sig(an)*100:.2f} | B {n['B']['frac']*100:+.2f} | C {n['C']['frac']*100:+.2f} | "
          f"even {eo['even']['A']['frac']*100:+.2f} odd {eo['odd']['A']['frac']*100:+.2f} (C: {eo['even']['C']['frac']*100:+.2f}, {eo['odd']['C']['frac']*100:+.2f}) | "
          f"lag1 {n['lag_cov']['1']['real_over_lag0']:+.2f},{n['lag_cov']['1']['fake_over_lag0']:+.2f} | {pull:+.1f} | fake/white {n['fake_over_white']:.2f}+-{n['fake_over_white_sd']:.2f} | {o['noise_ppm2']['A']:.0f}->{n['noise_ppm2']['A']:.0f}")
    note = (f"A=size.py method (own residual variance); B={n['B']['frac']*100:.2f} %, C={n['C']['frac']*100:.2f} % (fake dips: red factor {n['fake_over_white']:.2f}); "
            f"even {eo['even']['A']['frac']*100:.2f} %, odd {eo['odd']['A']['frac']*100:.2f} %; neighbour covariance {n['lag_cov']['1']['real_over_lag0']:+.2f} of variance"
            + (f"; notes.md quotes {NOTES[v]} ppm, size.py rerun on saved old columns {HAVE_VERBATIM[v]:.2f} %" if v in NOTES else ""))
    rows.append([v, round(ao["frac"], 5), round(sig(ao), 5), round(an["frac"], 5), round(sig(an), 5), note])
def comb(vs, key, m="A"):
    """Inverse-variance mean of the excess variance over depth^2 (signed, so a negative variance counts), then its square root."""
    x, s = [], []
    for v in vs:
        j = J(v, key); ref = j["ref_depth"]; x.append(j[m]["var_ppm2"] * 1e-12 / ref**2); s.append(j[m]["err_ppm2"] * 1e-12 / ref**2)
    x, s = np.array(x), np.array(s); w = 1 / s**2; xm = (w * x).sum() / w.sum(); sm = w.sum() ** -0.5
    return np.sqrt(xm), sm / (2 * np.sqrt(xm)), ((x - xm) ** 2 * w).sum()
for name, vs in (("combined HD189733b+HD209458b (4 visits)", V[:4]), ("combined all 11 visits", V), ("combined the other 7 visits (WASP-80b, WASP-107b, GJ3470b, WASP-39b)", V[4:])):
    ao, so, _ = comb(vs, "old"); an, sn, chi = comb(vs, "new")
    bn, sb, _ = comb(vs, "new", "B"); cn, sc, _ = comb(vs, "new", "C")
    print(f"{name}: old A {ao*100:.3f}+-{so*100:.3f} %  new A {an*100:.3f}+-{sn*100:.3f}  B {bn*100:.3f}+-{sb*100:.3f}  C {cn*100:.3f}+-{sc*100:.3f} %  (chi2 of new A about its mean {chi:.1f} for {len(vs)-1}); 0.39 % is {(0.0039-an)/sn:+.1f} sigma from new A")
    rows.append([name, round(ao, 5), round(so, 5), round(an, 5), round(sn, 5), f"inverse-variance mean of the excess variance, method A (B {bn*100:.3f} %, C {cn*100:.3f} %); chi2 of the new values about the mean {chi:.1f} for {len(vs)-1}"])
with open(OUT + "results.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["visit", "old_value", "old_error", "new_value", "new_error", "note"]); w.writerows(rows)
