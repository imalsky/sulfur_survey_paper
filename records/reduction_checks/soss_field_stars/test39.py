"""WASP-39b: does the correction bring our SOSS spectrum to spectra that hold no field star: the four ERS PRISM reductions (clean of saturation past 2.1 um)
and our NIRCam F322W2? The change of the difference between 2.10-2.33 um (predicted under 15 ppm) and 2.40-2.70 um (predicted 110-200 ppm)."""
import sys, pickle, glob, numpy as np
O = sys.argv[1] + "/"; B = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/"; A = pickle.load(open(O + "bins.pkl", "rb"))["WASP-39b"]; c = .5 * (A["lo"] + A["hi"]); ok = np.isfinite(A["base"])
def tbl(f):
    note = [l.strip() for l in open(f) if l[0] == "\\" and ("NOTE" in l or "REFERENCE" in l or "INSTR" in l)]; rows = [l.split() for l in open(f) if l[0] not in "\\|"]; out = []
    for z in rows:
        try: out.append([float(q) for q in z[:4]])
        except ValueError: pass
    return note, np.array(out)
S = {}
for f in sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/WASP-39b/*.tbl")):
    n, a = tbl(f); print(f.split("/")[-1], len(a), " ".join(n)[:230], a[0, 0] if len(a) else "", a[-1, 0] if len(a) else "")
    if len(a) > 20 and a[:, 0].min() < 2.0 and a[:, 0].max() > 3 and a[0, 2] > .5: S[f.split("/")[-1][-10:-4] + " " + " ".join(n)[-60:]] = (a[:, 0], a[:, 2] * 1e4, a[:, 3] * 1e4)
n = np.loadtxt(B + "inhouse_reductions/WASP-39b_F322W2/spectrum/F322W2_NRCALONG_R100.csv", delimiter=",", skiprows=1); S["our F322W2"] = (n[:, 1], n[:, 4] ** 2 * 1e6, n[:, 4] * (n[:, 5] + n[:, 6]) * 1e6)
def pairs(wl, d, e, add):
    lo, hi = A["lo"], A["hi"]; y, s, k = [], [], []
    for i in np.flatnonzero(ok & (c > 2.05)):
        q = (wl >= lo[i]) & (wl < hi[i]) & (e > 0) & np.isfinite(d)
        if q.any(): y.append(A["dep"][i] + add[i] - np.average(d[q], weights=1 / e[q] ** 2)); s.append(np.hypot(A["err"][i], np.sum(1 / e[q] ** 2) ** -.5)); k.append(i)
    return np.array(y), np.array(s), np.array(k)
for name, (wl, d, e) in S.items():
    for lab, add in (("before", 0 * c), ("after", np.nan_to_num(A["base"]))):
        y, s, k = pairs(wl, d, e, add); a = (c[k] > 2.1) & (c[k] < 2.33); b = (c[k] > 2.40) & (c[k] < 2.70); w = 1 / s ** 2
        if b.sum() < 3: continue
        mb = np.average(y[b], weights=w[b]); eb = w[b].sum() ** -.5
        if a.sum() > 2: ma = np.average(y[a], weights=w[a]); print("%-75s %-6s: SOSS minus it, 2.40-2.70 less 2.10-2.33 um: %+.0f +- %.0f ppm (%d and %d bins)" % (name, lab, mb - ma, np.hypot(eb, w[a].sum() ** -.5), b.sum(), a.sum()))
        else: T = np.nan_to_num(A["base"])[k]; print("%-75s %-6s: SOSS minus it over 2.43-2.70 um: %+.0f +- %.0f ppm (%d bins), no clean reference range" % (name, lab, mb, eb, b.sum()))
print("predicted by the neighbour: %.0f ppm" % (-np.average(np.nan_to_num(A["base"])[(c > 2.4) & (c < 2.7)], weights=1 / A["err"][(c > 2.4) & (c < 2.7)] ** 2)))
