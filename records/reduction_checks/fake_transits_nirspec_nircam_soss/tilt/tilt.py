"""Fake-transit test at native cadence: does the scatter of fake dips fitted out of transit match their quoted errors?

    fake.py NAME DETECTOR OUT_DIR     (Eureka! Python; reads Stage 4 light curves and the Stage 5 fit's limb darkening and orbit)

Each bin is fitted by least squares with the real transit, a line and one extra transit-shaped dip, at up to 14 places. The score
of a place is the rms over bins of (dip amplitude less the weighted mean of the bins) / quoted error. White-noise simulations with
the same times, masks and noise give the score expected when the errors are right.
"""
import glob, re, sys
import numpy as np, xarray as xr, pandas as pd, batman
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
name, det, out = sys.argv[1:4]
rng = np.random.default_rng(5)
d = xr.open_dataset(glob.glob(f"{P}{name}/{det}/Stage4_sci/*/*/*LCData.h5")[0])
s5 = sorted(glob.glob(f"{P}{name}/{det}/Stage5_sci/chunk*/S5_*/ap*"))
epf = {}
for line in open(s5[0] + "/S5_fit_par.epf"):
    f = line.split("#")[0].split()
    if len(f) > 1:
        try: epf[f[0]] = float(f[1])
        except ValueError: epf[f[0]] = f[1]
ecf = open(glob.glob(s5[0] + "/*.ecf")[0]).read()
mc = re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M); clip = eval(mc.group(1)) if mc else []
print("=====", name, det, "|", re.search(r"^run_myfuncs\s+.*", ecf, re.M).group(0)[:70].strip(), "| clip", clip, {k: epf[k] for k in ("t0", "time_offset", "per", "a", "inc", "ecc", "w", "limb_dark") if k in epf})
t = d.time.values.astype(float); nb = d.sizes["wavelength"]; n = len(t)
keep = np.ones(n, bool)
for a, b in clip: keep[a:(b if b is not None else n)] = False
F, bad = d.data.values.astype(float), d.mask.values.astype(bool)
em = {int(re.search(r"_ch(\d+)", f).group(1)): pd.read_csv(f).set_index("Parameter") for s in s5 for f in glob.glob(s + "/S5_emcee_fitparams_ch*.csv")}
print("bins", nb, "with a fit", len(em), "| points", n, "kept", keep.sum(), "| fit columns", list(em[min(em)].columns), "rows", list(em[min(em)].index))
p = batman.TransitParams(); p.t0 = epf["t0"] + epf["time_offset"]; p.per, p.a, p.inc, p.ecc, p.w = (epf[k] for k in ("per", "a", "inc", "ecc", "w"))
p.limb_dark = "quadratic"; ld = d["exotic-ld_quad"].values
rp = np.array([em[k]["50th"]["rp"] for k in range(nb)])
try: err5 = np.array([(em[k]["84th"]["rp"] - em[k]["16th"]["rp"]) / 2 for k in range(nb)])
except KeyError: err5 = np.array([(em[k].iloc[:, 2]["rp"] + em[k].iloc[:, 1]["rp"]) / 2 for k in range(nb)])
dt = np.median(np.diff(t))
def dip(k, sh):
    p.rp, p.u = rp[k], list(ld[k]); return (1 - batman.TransitModel(p, t - sh, supersample_factor=3, exp_time=dt).light_curve(p)) / rp[k] ** 2
q0 = dip(nb // 2, 0.0); dur = np.ptp(t[q0 > .01 * q0.max()])
places = [k for k in (-1.3, -1.15, -1, -.85, -.7, -.55, -.4, .4, .55, .7, .85, 1, 1.15, 1.3) if ((dip(nb // 2, k * dur) > .5) & keep).sum() > .35 * ((q0 > .5) & keep).sum()]
wl = d.wavelength.values; x = t - t[keep].mean(); data = []
ramp = [np.exp(-np.median([em[k]["50th"]["r1"] for k in range(nb)]) * (t - t[keep][0]))] if "r1" in em[0].index else []  # rate held at the fit's median
if "step0" in em[0].index: ramp.append((t >= t[0] + epf["steptime0"]).astype(float))  # tilt event, its size free per bin
for k in range(nb):
    g = keep & np.logical_not(bad[k]) & np.isfinite(F[k]); y = F[k] / np.median(F[k][g])
    A = np.stack([dip(k, 0), np.ones(n), x] + ramp, 1)
    for _ in range(3):
        b = np.linalg.lstsq(A[g], y[g], rcond=None)[0]; r = y - A @ b; s = 1.4826 * np.median(abs(r[g] - np.median(r[g]))); g &= abs(r) < 5 * s
    data.append((g, y, r[g].std(ddof=3)))
def lsq(A, y):
    N = np.linalg.inv(A.T @ A); b = N @ (A.T @ y); r = y - A @ b
    return b[0], np.sqrt(N[0, 0] * (r**2).sum(0) / (len(A) - A.shape[1]))
NS = 300
def score(dd, ee):
    w = 1 / ee**2; m = (w * dd).sum(0, keepdims=True) / w.sum(0, keepdims=True); return np.sqrt((((dd - m) / ee) ** 2).sum(0) / (len(dd) - 1)), m
noise = [rng.standard_normal((n, NS)) for _ in range(nb)]  # one noise series per simulation, the same for every dip place
R = {}
for sh in [None] + places:
    o = []
    for k, (g, y, s) in enumerate(data):
        A = np.stack([dip(k, (sh or 0) * dur), np.ones(n), x] + ramp + ([dip(k, 0)] if sh is not None else []), 1)[g]
        o.append(lsq(A, np.concatenate([y[g][:, None], noise[k][g] * s], 1)))
    R[sh] = np.array([a for a, _ in o]) * 1e6, np.array([b for _, b in o]) * 1e6
print("transit %.2f h, observation %.2f h | our error over the fit's own, median %.2f | our depth minus the fit's: rms %.0f ppm (median error %.0f)" % (dur * 24, np.ptp(t[keep]) * 24, np.nanmedian(R[None][1][:, 0] / (2 * rp * err5 * 1e6)), np.std(-R[None][0][:, 0] - rp**2 * 1e6), np.median(R[None][1][:, 0])))
S = [score(*R[sh]) for sh in places]; sc = np.array([a for a, _ in S]); cm = np.array([b[0] for _, b in S]); ce = np.array([1 / np.sqrt((1 / R[sh][1] ** 2).sum(0)) for sh in places])
for i, sh in enumerate(places): print(f"  dip at {sh:+.2f} T: score {sc[i,0]:.2f} (white {sc[i,1:].mean():.2f} +- {sc[i,1:].std():.2f}), error {np.median(R[sh][1][:,0]):.0f} ppm; all bins together {cm[i,0]:+.0f} +- {ce[i,0]:.0f} ppm ({cm[i,0]/ce[i,0]:+.1f} sigma)")
m, c2 = sc.mean(0), np.sqrt(((cm / ce) ** 2).mean(0))
print(f"  MEAN {m[0]:.2f}; white {m[1:].mean():.2f} +- {m[1:].std():.2f}, 99 % {np.percentile(m[1:],99):.2f} | shared by all bins, rms in sigma {c2[0]:.2f} (white {c2[1:].mean():.2f}, 99 % {np.percentile(c2[1:],99):.2f})")
z = np.array([(R[sh][0] - s_[1]) / R[sh][1] for sh, s_ in zip(places, S)]); per = np.sqrt((z**2).mean(0)); lim = np.percentile(per[:, 1:], 99)
print("  per bin, rms over places: median %.2f (white %.2f); above the white 99 %% limit %.2f: %d of %d, at" % (np.median(per[:, 0]), np.median(per[:, 1:]), lim, (per[:, 0] > lim).sum(), nb), wl[per[:, 0] > lim].round(3))
e = np.linspace(0, nb, 5).astype(int); print("  by quarter of the band:", " ".join(f"{wl[a]:.2f}-{wl[b-1]:.2f}: {np.sqrt((z[:,a:b,0]**2).mean()):.2f}" for a, b in zip(e[:-1], e[1:])))

def tilt(dd, ee):
    """Weighted line and curve through dip amplitude against wavelength: slope in sigma, slope in ppm across the band, curvature in sigma."""
    u = (wl - wl.min()) / np.ptp(wl) - .5; r = []
    for deg in (1, 2):
        A = np.stack([u**j for j in range(deg + 1)], 1); W = 1 / ee[:, 0] ** 2; N = np.linalg.inv(A.T @ (A * W[:, None])); b = N @ (A.T @ (dd * W[:, None])); r.append((b[deg], np.sqrt(N[deg, deg])))
    return r[0][0] / r[0][1], r[0][0], r[1][0] / r[1][1], r[0][1]
T = [tilt(*R[sh]) for sh in places]
sl, cu = np.array([a[0] for a in T]), np.array([a[2] for a in T]); sr, cr = np.sqrt((sl**2).mean(0)), np.sqrt((cu**2).mean(0)); sm = abs(sl).max(0)
nbc = np.array([(z[i][:-1] * z[i][1:]).mean(0) / (z[i] ** 2).mean(0) for i in range(len(places))]).mean(0)
print("TILT", name, det, "bins", nb, f"| score {m[0]:.2f} (99% {np.percentile(m[1:],99):.2f}) | slope rms {sr[0]:.2f} sigma (white {sr[1:].mean():.2f}, 99% {np.percentile(sr[1:],99):.2f}) max {sm[0]:.1f} (99% {np.percentile(sm[1:],99):.1f}) = rms {np.sqrt(np.mean([a[1][0]**2 for a in T])):.0f} ppm across band | curve rms {cr[0]:.2f} (99% {np.percentile(cr[1:],99):.2f}) | neighbour corr {nbc[0]:+.2f} (99% {np.percentile(nbc[1:],99):+.2f}) | shared {c2[0]:.2f}")
print("   slope by place", dict(zip(places, sl[:, 0].round(1))), "real-transit slope error %.0f ppm" % tilt(*R[None])[3])
np.savez(f"{out}/tilt_{name}_{det}.npz", wl=wl, places=places, amp=np.array([R[s][0][:, 0] for s in places]), err=np.array([R[s][1][:, 0] for s in places]), sl=sl[:, 0], cu=cu[:, 0], cm=cm[:, 0], ce=ce, err0=R[None][1][:, 0])
