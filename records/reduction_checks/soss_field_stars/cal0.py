import sys; sys.path.insert(0, sys.argv[1])
from geom import *
for v in ["WASP-96b", "WASP-39b", "WASP-107b", "TOI-1130b", "WASP-166b"]:
    pa, yr, pw = header(v); ids, dx, dy, r, t = offsets(v, pa, yr); g = r["phot_g_mean_mag"]
    print("==", v, "PA", round(pa, 2), "year", round(yr, 2), "target", ids[t], g[t])
    for i in np.argsort(g)[:26]:
        if abs(dy[i]) < 330 or ids[i] == "4990044874536787328": print("  ", ids[i], "G %.2f RP %.2f Teff %.0f dx %.0f dy %.0f" % (g[i], r["phot_rp_mean_mag"][i], r["teff_gspphot"][i], dx[i], dy[i]))
