"""HD 209458b: time series of ours/theirs (sum over bins), binned, to see whether the difference is transit-shaped
(additive or depth) or a baseline/ramp difference. usage: ratio_time.py FILT"""
import sys
import h5py, numpy as np, batman
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/shared_shift")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import hd209_flux as H
import lib as L
filt = sys.argv[1]
c = H.CASES[filt]
v = L.our_visit(f"HD209458b_{filt}", "nrcalong")
with h5py.File(c["theirs"]) as h:
    tt = h["time"][()].astype(float); tf = h[c["key"]][()].astype(float)
    lo, hi = h["wave_low"][()], h["wave_hi"][()]
with h5py.File(c["spec"]) as h:
    om = h["optmask"][()] != 0; w = h["wave_1d"][()]
    opt = H.binmean(h["optspec"][()].astype(float), om, w, lo, hi)
    sky = H.binmean(h["skylev"][()].astype(float), om, w, lo, hi)
    cy = h["centroid_y"][()]; sy = h["centroid_sy"][()]
O = np.nansum(opt, 0); T = np.nansum(tf, 0)
good = np.isfinite(O) & np.isfinite(T) & (O > 0) & (T > 0)
for a, b in v["clip"]: good[a:b] = False
r = O / T
q = batman.TransitParams(); o = v["orbit"]
q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.rp, q.limb_dark, q.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.12, "quadratic", [0.07, 0.12]
tr = batman.TransitModel(q, tt).light_curve(q)
intr = tr < 1
g = good & (np.abs(r - np.nanmedian(r[good])) < 10 * 1.4826 * np.nanmedian(np.abs(r[good] - np.nanmedian(r[good]))))
t0 = tt[g].mean()
X = np.column_stack([np.ones(g.sum()), tt[g] - t0, (tt[g] - t0) ** 2, 1 - tr[g]])
beta, *_ = np.linalg.lstsq(X, r[g], rcond=None)
res = r[g] - X @ beta
cov = np.linalg.inv(X.T @ X) * np.var(res)
dep = 1 - tr.min()
print(f"{filt}: ratio ours/theirs white, quadratic baseline + transit-shaped term: transit coef {beta[3]*1e6:+.1f} +- {np.sqrt(cov[3,3])*1e6:.1f} ppm of ratio "
      f"(depth-equivalent change of ours vs theirs {-beta[3]/beta[0]*1e6:+.1f} ppm); baseline lin {beta[1]*1e6:+.1f} ppm/d quad {beta[2]*1e6:+.1f} ppm/d2")
Xl = X[:, [0, 1, 3]]
bl, *_ = np.linalg.lstsq(Xl, r[g], rcond=None)
print(f"  linear baseline only: depth-equivalent {-bl[2]/bl[0]*1e6:+.1f} ppm")
nb = 40
edges = np.linspace(tt[g].min(), tt[g].max(), nb + 1)
print("  t-t0(h)  ratio/median-1 (ppm)  in-transit  skyfrac(ppm change)  centroid_y  width")
S = np.nansum(sky, 0)
for a, b in zip(edges[:-1], edges[1:]):
    k = g & (tt >= a) & (tt < b)
    print(f"  {((a+b)/2-o['t0'])*24:+6.2f}  {(np.median(r[k])/np.median(r[g])-1)*1e6:+8.1f}  {intr[k].mean():.2f}  "
          f"{(np.median(S[k]/O[k])/np.median(S[g]/O[g])-1)*1e6:+8.0f}  {np.median(cy[k]):.4f}  {np.median(sy[k]):.4f}")
