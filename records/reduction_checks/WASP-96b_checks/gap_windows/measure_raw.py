"""Depths of the proc_raw.py variants and their integration-by-integration match to the paper's Zenodo exoTEDRF curves.
White light over our Stage 4 columns minus the masked ones (as mast_default); fit = measure.fit (paper orbit,
Stagger quadratic, linear baseline, least squares). For each variant: white depth, 4 sub-band depths, depth minus the
paper's curves, and the ratio variant/paper fitted with c0 + c1 t + A (1 - transit)/(1 - min): A in ppm with its
error, and the rms of the ratio about that fit (lower = closer match).  usage: measure_raw.py DET NAME [NAME ...]"""
import glob, json, sys, h5py
import numpy as np
import batman
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked)
cols, w = x[sel], wave[sel]
bands = np.array_split(np.argsort(w), 4)
u = M.stagger_quad([lo], [hi])[0]
ub = [M.stagger_quad([w[b].min()], [w[b].max()])[0] for b in bands]
th = M.theirs_lc(np.array([lo]), np.array([hi]))
# their 4 bands on the same wavelength edges
thb = [M.theirs_lc(np.array([w[b].min()]), np.array([w[b].max() + 1e-9]))["flux"][0] for b in bands]
f_th = th["flux"][0]
ser = np.loadtxt(P + f"/scratch/wasp96b_depth/out/white_series_{DET}.txt")  # bmjd ours mast theirs
t = ser[:, 0]
z = np.zeros(len(t), bool)
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p); tt = t - t.mean()
X = np.vstack([np.ones_like(tt), tt, (1 - tm) / (1 - tm.min())]).T
def ratio(a, b):
    r = a / b; r = r / np.nanmedian(r); k = np.isfinite(r); k[0] = False
    c, *_ = np.linalg.lstsq(X[k], r[k], rcond=None)
    res = r[k] - X[k] @ c
    cov = np.linalg.inv(X[k].T @ X[k]) * res.var(ddof=3)
    return c[2] * 1e6, np.sqrt(cov[2, 2]) * 1e6, res.std() * 1e6
d_th = M.fit(t, f_th, z, u)
d_thb = [M.fit(t, fb, z, uu) for fb, uu in zip(thb, ub)]
print(f"{DET} paper (Zenodo) white {d_th:.1f}  bands {np.round(d_thb, 0)}")
for nm, f_ref in (("ours", ser[:, 1]), ("mast", ser[:, 2])):
    A, eA, rms = ratio(f_ref, f_th)
    print(f"{DET} {nm:10s} white {M.fit(t, f_ref, z, u):8.1f}  -paper {M.fit(t, f_ref, z, u) - d_th:+7.1f} | ratio/paper transit term {A:+7.1f} +- {eA:5.1f} ppm, rms {rms:6.1f}")
for name in sys.argv[2:]:
    dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_{name}.npz")
    spec, tv = dat["spec"], dat["t"]
    assert np.abs(tv - t).max() * 86400 < 1, "time mismatch"
    fw = spec[:, cols].sum(1)
    dw = M.fit(t, fw, z, u)
    db = [M.fit(t, spec[:, cols[b]].sum(1), z, uu) for b, uu in zip(bands, ub)]
    A, eA, rms = ratio(fw, f_th)
    Am, eAm, rmsm = ratio(fw, ser[:, 2])
    print(f"{DET} {name:10s} white {dw:8.1f}  -paper {dw - d_th:+7.1f}  bands-paper {np.round(np.array(db) - d_thb, 0)} | ratio/paper transit {A:+7.1f} +- {eA:5.1f}, rms {rms:6.1f} | ratio/mast transit {Am:+7.1f} +- {eAm:5.1f}, rms {rmsm:6.1f}  [{str(dat['variant'])}]")
