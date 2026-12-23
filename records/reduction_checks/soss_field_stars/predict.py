import sys; exec(open(sys.argv[1] + "/model.py").read())
import pickle
np.seterr(all="ignore")
ED = np.arange(1.0, 2.81, .1)
def show(wl, p): return " ".join("%.1f" % np.nanmean(p[(wl >= a) & (wl < a + .1)]) for a in ED[:-1])
if __name__ == "__main__":
    SP = {}; print("columns: mean ppm in 0.1 um bins from", " ".join("%.1f" % a for a in ED[:-1]))
    for v in HOST:
        fr = Frame(v); ids, dx, dy, r, t = fr.off; rp = r["phot_rp_mean_mag"]
        s = np.loadtxt(D + f"{v}_SOSS/spectrum/SOSS_ORDER1_R100.csv", delimiter=",", skiprows=1); dep = np.interp(fr.wl1, s[:, 1], s[:, 4] ** 2) * 1e6
        F = np.where(fr.F > 0.02 * np.nanmedian(fr.F), fr.F, np.nan)
        tot = np.zeros(2048); n = 0; stars = []
        print("==", v, "host RP %.2f, box flux at 1.4 um %.0f, colour Teff %.0f (table %d)" % (rp[t], np.nanmedian(F[1430:1480]), colour_teff(r["phot_g_mean_mag"][t] - rp[t]), HOSTT[v]))
        for i in range(len(ids)):
            if i == t or not (DX[0] < dx[i] < DX[1]) or not (-900 < dy[i] < 260): continue
            n += 1; im, te, rpi = fr.image(i); p = fr.box(im, fr.cen[1]) / F * dep; tot += np.nan_to_num(p); m = np.nanmax(gaussian_filter1d(np.nan_to_num(p), 8)[(fr.wl1 > 1.02) & (fr.wl1 < 2.79)]); stars.append((m, i, te, rpi))
            if m > 2: print("  %s G %.2f RP %.2f Teff %.0f dx %.0f dy %.0f peak %.0f | %s" % (ids[i], r["phot_g_mean_mag"][i], rpi, te, dx[i], dy[i], m, show(fr.wl1, p)))
        print("  ALL %d neighbours | %s" % (n, show(fr.wl1, tot))); SP[v] = dict(wl=fr.wl1, tot=tot, dep=dep, stars=stars)
    pickle.dump(SP, open(O + "predict.pkl", "wb"))
