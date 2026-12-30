"""Is the published 2026 correction applied with the columns reversed? The flux the record removed, fitted with the predicted neighbour in its true
columns and in mirrored columns; and the depth of the published spectra near column 1251 (1.60 um), where a mirrored order 0 would raise it."""
import sys; exec(open(sys.argv[1] + "/sub96b.py").read().split("# depths without")[0].split("print(\"their corrected")[0])
x = np.arange(2048); m = q & np.logical_not((x > 775) & (x < 805)) & np.logical_not((x > 1230) & (x < 1272)); y = r - 1; X0 = -c30 / F30
print("array order in the record: wavelength", "rises" if np.nanmean(np.diff(z["wt"])) > 0 else "falls", "with index; ours falls with detector column")
for shift in (2046, 2047, 2048):
    c_m = np.interp(shift - x, x, np.nan_to_num(c30)); X1 = -c_m / F30
    for nb in (1, 2, 3):
        B = [X0, X1] + [((x - 1000) / 1000.) ** k for k in range(nb)]; A_ = np.stack(B, 1); s = m & (np.abs(y - np.nanmedian(y[m])) < .02); w = np.sqrt(F30[s])
        def go(cols):
            G = A_[s][:, cols] * w[:, None]; p = np.linalg.lstsq(G, y[s] * w, rcond=None)[0]; rr = y[s] * w - G @ p; C = np.linalg.inv(G.T @ G) * (rr @ rr) / (s.sum() - len(cols)) * 25; return p, np.sqrt(np.diag(C)), rr @ rr
        base = list(range(2, 2 + nb)); p, e, c2 = go([0, 1] + base); c0 = go(base)[2]; ct = go([0] + base)[2]; cm = go([1] + base)[2]
        if shift == 2047: print("baseline %d terms: true-column share %.2f +- %.2f, mirrored share %.2f +- %.2f | residual sum of squares relative to no neighbour: true only %.3f, mirrored only %.3f, both %.3f" % (nb, p[0], e[0], p[1], e[1], ct / c0, cm / c0, c2 / c0))
print("order 0: flux missing in the record, columns 783-797: %.2f %%; columns 1250-1264: %.2f %%; edges of the missing block:" % (100 * (np.nanmedian(r[783:798]) - np.nanmedian(np.r_[r[765:780], r[801:815]])), 100 * (np.nanmedian(r[1250:1262]) - np.nanmedian(np.r_[r[1225:1238], r[1268:1280]]))), [int(k) for k in np.flatnonzero((np.abs(x - 1251) < 30) & (y < -.01))][::1][:1], [int(k) for k in np.flatnonzero((np.abs(x - 1251) < 30) & (y < -.01))][-1:], "wavelengths", wu[1240], wu[1263])
A = pickle.load(open(O + "bins.pkl", "rb"))["WASP-96b"]; PS = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/"
rad = np.loadtxt(PS + "pass_bar_references/WASP-96b/SOSS_order1_Radica.csv", delimiter=",", skiprows=1)
def tbl(n): 
    a = np.array([[float(v_) for v_ in l.split()[:4]] for l in open(PS + "raw/WASP-96b/" + n) if l[0] not in "\\|"]); return a[a[:, 3] > 0]
S = {"Radica 2026 R=300": (rad[:, 1], rad[:, 4] ** 2 * 1e6, 2 * rad[:, 4] * rad[:, 5] * 1e6), "Radica 2023 pixel": (tbl("WASP_96_b_3.11667_5310_1.tbl")[:, 0], tbl("WASP_96_b_3.11667_5310_1.tbl")[:, 2] * 1e4, tbl("WASP_96_b_3.11667_5310_1.tbl")[:, 3] * 1e4), "Wang 2026": (tbl("WASP_96_b_3.11667_5995_1.tbl")[:, 0], tbl("WASP_96_b_3.11667_5995_1.tbl")[:, 2] * 1e4, tbl("WASP_96_b_3.11667_5995_1.tbl")[:, 3] * 1e4), "ours R=100": (.5 * (A["lo"] + A["hi"]), A["dep"], A["err"])}
a, b = wu[1263], wu[1240]
for n, (wl, d, e) in S.items():
    i = (wl > a) & (wl < b); o = ((wl > a - .06) & (wl < a - .004)) | ((wl > b + .004) & (wl < b + .06)); av = lambda s: (np.average(d[s], weights=1 / e[s] ** 2), np.sum(1 / e[s] ** 2) ** -.5)
    if i.any(): print("  %-18s depth in %.4f-%.4f um minus its neighbours: %+.0f +- %.0f ppm (%d points)" % (n, a, b, av(i)[0] - av(o)[0], np.hypot(av(i)[1], av(o)[1]), i.sum()))
print("  expected from the flux the record removed there: %+.0f ppm" % (-(np.nanmedian(r[1250:1262]) - 1) * 14100))
