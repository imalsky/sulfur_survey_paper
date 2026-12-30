import sys; exec(open(sys.argv[1] + "/sub96b.py").read().split("# depths without")[0].split("print(\"their corrected")[0])
r2 = median_filter = None
from scipy.ndimage import median_filter
print("record over ours in the same box, minus 1, per cent, 8-column medians near the order 0 (columns 783-797):", " ".join("%d:%+.2f" % (k, 100 * (np.nanmedian(r[k:k + 4]) - 1)) for k in range(740, 850, 4)))
print("and near its mirror image, columns 1240-1270:", " ".join("%d:%+.2f" % (k, 100 * (np.nanmedian(r[k:k + 4]) - 1)) for k in range(1220, 1290, 4)))
rm = np.array([np.nanmedian(r[max(k - 12, 0):k + 13]) for k in range(2048)])
print("25-column medians, per cent, every 40 columns (column: record, predicted neighbour):", " ".join("%d:%+.2f,%+.2f" % (k, 100 * (rm[k] - 1), -100 * np.nanmedian((c30 / F30)[k - 12:k + 13])) for k in range(100, 1980, 40)))
A = pickle.load(open(O + "bins.pkl", "rb"))["WASP-96b"]; c = .5 * (A["lo"] + A["hi"])
rows = [l.split() for l in open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/WASP-96b/WASP_96_b_3.11667_5310_1.tbl") if l[0] not in "\\|"]
W = np.array([[float(x) for x in z_[:4]] for z_ in rows]); print("Radica 2023 table:", len(W), W[0], W[-1]); W = W[(W[:, 0] > .87) & (W[:, 3] > 0)]; x, d, e = W[:, 0], W[:, 2] * 1e4, W[:, 3] * 1e4
p = np.array([np.average(d[q_], weights=1 / e[q_] ** 2) if (q_ := (x >= a) & (x < b)).any() else np.nan for a, b in zip(A["lo"], A["hi"])])
for top in (2.0, 2.8):
    u = np.isfinite(p) & (c > 1.02) & (c < top) & np.logical_not((A["hi"] > 2.0437) & (A["lo"] < 2.0589)) & np.logical_not((A["hi"] > 1.0806) & (A["lo"] < 1.0914)); w = 1 / A["err"][u] ** 2; T = A["base"][u]; T = T - np.average(T, weights=w)
    for lab, add in (("ours", 0), ("ours corrected", A["base"])):
        y = (p - A["dep"] - add)[u]; y = y - np.average(y, weights=w); sd = np.sqrt(np.average(y ** 2, weights=w)); print("Radica 2023, 1.02-%.1f um, %d bins, %-14s: chi2 %.1f, scatter %.0f ppm, share of the template left %+.2f +- %.2f" % (top, u.sum(), lab, (w * y ** 2).sum(), sd, (w * T * y).sum() / (w * T * T).sum(), np.sqrt((w ** 2 * T ** 2 * sd ** 2).sum()) / (w * T * T).sum()))
