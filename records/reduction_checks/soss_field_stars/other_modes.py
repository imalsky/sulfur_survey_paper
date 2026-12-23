"""The same Gaia screen for the 29 NIRSpec, NIRCam and MIRI visits: every neighbour whose light can share the target's extraction box, with its flux
ratio at the mode's wavelength (PHOENIX spectra scaled to Gaia RP, colour temperature from G-RP) and the depth change if ALL its light entered the box."""
import sys; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
import json, re, warnings; warnings.simplefilter("ignore")
M = json.load(open(O + "mast.json")); SCI = {"G395H": "NRS_BRIGHTOBJ", "G395M": "NRS_BRIGHTOBJ", "F322W2": "NRC_TSGRISM", "F444W": "NRC_TSGRISM", "MIRI_LRS": "MIR_LRS-SLITLESS"}
LAM = {"G395H": 3.1, "G395M": 3.1, "F322W2": 3.1, "F444W": 3.1, "MIRI_LRS": 3.1}   # the PHOENIX grid used here ends at 3.2 um: the ratio is flat (Rayleigh-Jeans) past it to ~20 %
# box half-width plus a 1 deg angle error, cross dispersion; and how far along the dispersion a star can be, arcsec
WIN = {"F322W2": (1.6, 100), "F444W": (1.6, 70), "MIRI_LRS": (1.6, 40)}; ANG = {"F322W2": 0.0, "F444W": 0.0, "MIRI_LRS": 4.8}
DEP = {}
for v, x in M.items():
    mode = x["mode"]
    if mode == "SOSS": continue
    s = [y for y in x["rows"] if y.get("exp_type") == SCI[mode]][0]; h = re.sub(r"b(_.*)?$", "", v); h = h.replace("HD189733", "HD189733")
    yr = 2000 + (s["expstart"] - 51544.5) / 365.25; ids, ra, dec, r = gaia(h, yr); g, rp = r["phot_g_mean_mag"], r["phot_rp_mean_mag"]
    E = (ra - s["targ_ra"]) * np.cos(np.radians(dec)) * 3600; N = (dec - s["targ_dec"]) * 3600; sep = np.hypot(E, N); t = np.nanargmin(np.where(sep < 3, g, 99)); E -= E[t]; N -= N[t]; sep = np.hypot(E, N)
    tt = colour_teff(g[t] - rp[t]); tt = tt if np.isfinite(tt) else 6000
    f0 = glob.glob(D + v + "/spectrum/*R100.csv"); dep = np.median(np.loadtxt(f0[0], delimiter=",", skiprows=1)[:, 4]) ** 2 * 1e6 if f0 else np.nan
    def rat(i):
        te = colour_teff(g[i] - rp[i]); te = te if np.isfinite(te) else 3500; rr = rp[i] if np.isfinite(rp[i]) else g[i] - .9; return float(ratio(te, rr, tt, rp[t], np.array([LAM[mode]]))[0])
    oth = [i for i in range(len(ids)) if i != t]; near = min(oth, key=lambda i: sep[i])
    if mode in WIN:
        p = np.radians(s["gs_v3_pa"] + ANG[mode]); yy = N * np.cos(p) + E * np.sin(p); xx = E * np.cos(p) - N * np.sin(p); cross, along = (yy, xx) if mode != "MIRI_LRS" else (xx, yy)
        hit = [i for i in oth if abs(cross[i]) < WIN[mode][0] and abs(along[i]) < WIN[mode][1]]; txt = "; ".join("G %.1f cross %+.1f along %+.0f arcsec ratio %.1e -> %.1f ppm" % (g[i], cross[i], along[i], rat(i), rat(i) * dep) for i in sorted(hit, key=lambda i: g[i])[:4]) or "none in the window"
    else:
        hit = [i for i in oth if sep[i] < 3]; txt = "; ".join("G %.1f at %.1f arcsec ratio %.1e -> %.1f ppm if inside" % (g[i], sep[i], rat(i), rat(i) * dep) for i in hit) or "none within 3 arcsec of the 1.6 arcsec aperture"
        br = [i for i in oth if sep[i] < 20 and g[i] - g[t] < 4]; txt += ("; bright neighbour outside: " + ", ".join("G %.1f at %.1f arcsec" % (g[i], sep[i]) for i in br)) if br else ""
    print("%s | %s | target G %.1f, sep of the match OK | nearest G %.1f at %.1f arcsec | %s" % (v, mode, g[t], g[near], sep[near], txt))
