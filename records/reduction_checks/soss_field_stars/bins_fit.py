"""Depth lost to dispersed neighbours in every R=100 order-1 bin of every SOSS visit, its range for a +-4 px error of each star's position, and the test
on WASP-96b against the two published corrected spectra. Depth change = depth x (neighbour flux) / (target flux) in the box."""
import sys, csv; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
PUBLISHED.update({"4990044874536787328": (-529.0, -20.6), "3643098772089343104": (-965.0, -52.5)})  # fitted in the deep frames (posfit.py)
import warnings; warnings.simplefilter("ignore")
K = {"4990044874536787328": 1.045, "3643098772089343104": 1.05, "6715688452613057664": 0.045}   # measured in the frame (amp_rot96.log); every other star 1 (Gaia)
PS = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/"
def total(fr, idx, mode, a=0, b=0):
    ids = fr.off[0]; c = np.zeros(2048); ox, oy = fr.off[1].copy(), fr.off[2].copy()
    for i in idx:
        fr.off[1][i], fr.off[2][i] = ox[i] + a, oy[i] + b; c += np.nan_to_num(fr.box(fr.image(i)[0], fr.cen[1])) * (K.get(ids[i], 1.0) if mode == "frame" else (1.0 if ids[i] != "6715688452613057664" else 0.045))
    fr.off[1][:], fr.off[2][:] = ox, oy; return c
ALL = {}
for v in ("WASP-39b", "WASP-96b", "TOI-1130b"):
    fr = Frame(v); ids, dx, dy, r, t = fr.off; s = np.loadtxt(D + f"{v}_SOSS/spectrum/SOSS_ORDER1_R100.csv", delimiter=",", skiprows=1)
    lo, hi, dep, err = s[:, 2], s[:, 3], s[:, 4] ** 2 * 1e6, 2 * s[:, 4] * .5 * (s[:, 5] + s[:, 6]) * 1e6
    idx = [i for i in range(len(ids)) if i != t and DX[0] < dx[i] < DX[1] and -900 < dy[i] < 260]
    F = np.where(fr.F > 0.02 * np.nanmedian(fr.F), fr.F, np.nan)
    def bin_(c): return np.array([d_ * np.nansum(c[q]) / np.nansum((F - c)[q]) if (q := (fr.wl1 >= a) & (fr.wl1 < b) & np.isfinite(F)).any() else np.nan for a, b, d_ in zip(lo, hi, dep)])
    base = bin_(total(fr, idx, "frame")); gaia_only = bin_(total(fr, idx, "gaia")); near = [i for i in idx if np.nanmax(np.abs(bin_(total(fr, [i], "frame")))) > 1]; base1 = bin_(total(fr, near, "frame"))
    if v == "WASP-96b": rng = [base]
    else: rng = [bin_(total(fr, near, "frame", a, b)) + base - base1 for a in (-4, 0, 4) for b in (-4, 0, 4)] if near else [base]
    lo_, hi_ = np.nanmin(rng, 0), np.nanmax(rng, 0); use = lo > 1.02; w = 1 / err ** 2; m = np.nansum((base * w)[use]) / np.nansum(w[use]); ratio_ = np.abs(base - m) / err
    k = np.nanargmax(np.where(use, base / err, -1)); print("%s: %d bins past 1.02 um | peak %.1f ppm = %.2f of the error (%.0f ppm) at %.3f um; range there for +-4 px %.0f-%.0f | bins with change > 0.1 / 0.2 / 0.3 / 0.5 / 1 of the error: %s | whole-spectrum chi2 of the change %.1f" % (v, use.sum(), base[k], base[k] / err[k], err[k], .5 * (lo + hi)[k], lo_[k], hi_[k], [int((base[use] / err[use] > z).sum()) for z in (.1, .2, .3, .5, 1)], np.nansum(((base - m) / err)[use] ** 2)))
    ALL[v] = dict(lo=lo, hi=hi, dep=dep, err=err, base=base, gaia=gaia_only, lo_=lo_, hi_=hi_)
    with open(O + f"fit/depth_change_{v}.csv", "w") as g:
        g.write("wl_lo,wl_hi,depth_ppm,error_ppm,neighbour_ppm,neighbour_ppm_low,neighbour_ppm_high\n"); [g.write("%.6f,%.6f,%.1f,%.1f,%.2f,%.2f,%.2f\n" % z) for z in zip(lo, hi, dep, err, base, lo_, hi_)]
pickle.dump(ALL, open(O + "fit/bins.pkl", "wb"))
