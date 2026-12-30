"""WASP-96b: published corrected minus ours, before and after our correction, one constant removed."""
import sys, pickle, numpy as np
O = sys.argv[1] + "/"; A = pickle.load(open(O + "bins.pkl", "rb"))["WASP-96b"]; PS = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/"
rad = np.loadtxt(PS + "pass_bar_references/WASP-96b/SOSS_order1_Radica.csv", delimiter=",", skiprows=1); R = (rad[:, 1], rad[:, 4] ** 2 * 1e6, 2 * rad[:, 4] * rad[:, 5] * 1e6)
rows = [l.split() for l in open(PS + "raw/WASP-96b/WASP_96_b_3.11667_5995_1.tbl") if l[0] not in "\\|"]; W = np.array([[float(x) for x in z[:4]] for z in rows]); W = W[W[:, 0] > 0.87]; Wg = (W[:, 0], W[:, 2] * 1e4, W[:, 3] * 1e4)
c = .5 * (A["lo"] + A["hi"]); skip = (A["hi"] > 1.0806) & (A["lo"] < 1.0914)
for name, (x, d, e) in (("Radica 2026", R), ("Wang 2026", Wg)):
    p = np.array([np.average(d[q], weights=1 / e[q] ** 2) if (q := (x >= a) & (x < b)).any() else np.nan for a, b in zip(A["lo"], A["hi"])])
    for top in (2.0, 2.8):
        u = np.isfinite(p) & (c > 1.02) & (c < top) & np.logical_not(skip) & np.logical_not((A["hi"] > 2.0437) & (A["lo"] < 2.0589)); w = 1 / A["err"][u] ** 2; band = (c[u] > 1.3) & (c[u] < 1.8)
        for lab, add in (("ours", 0), ("ours + correction (frame k 1.07)", A["base"]), ("ours + correction (Gaia alone)", A["gaia"])):
            y = (p - A["dep"] - add)[u]; y = y - np.average(y, weights=w); sd = np.sqrt(np.average(y ** 2, weights=w))
            x2 = np.average(y[band], weights=w[band]) - np.average(y[np.logical_not(band)], weights=w[np.logical_not(band)]); se = np.sqrt(sd ** 2 * w[band].dot(w[band]) / w[band].sum() ** 2 + sd ** 2 * w[np.logical_not(band)].dot(w[np.logical_not(band)]) / w[np.logical_not(band)].sum() ** 2)
            T = A["base"][u]; T = T - np.average(T, weights=w); amp = (w * T * y).sum() / (w * T * T).sum(); sa = np.sqrt((w ** 2 * T ** 2 * sd ** 2).sum()) / (w * T * T).sum()
            print("%s, 1.02-%.1f um, %d bins, %-34s: chi2 %.1f, weighted scatter %.0f ppm, 1.3-1.8 um minus the rest %+.0f +- %.0f ppm, share of the template still left %+.2f +- %.2f" % (name, top, u.sum(), lab, (w * y ** 2).sum(), sd, x2, se, amp, sa))
