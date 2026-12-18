"""The three published light-curve sets (Eureka!, SPARTA, Tiberius) and ours through one fit (the driver model:
our orbit, our fixed ExoTiC-LD, ramp r1 5-100), 5-10 um. If they agree with each other under one fit, the
published Eureka! excess at the blue end is its fit. Also: the LD step redone in Kipping q-space as the record
(q1, q2 free in [0, 1], prior N(table, 0.1)).
"""

import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import lcfit as L

e1 = pd.read_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp1_split.csv")
t, d, e, k, ld_o, ex = L.ours()
out = {"ours": [], "Eureka": [], "SPARTA": [], "Tiberius": []}
Fo = L.Fitter(t)
for i in range(20):
    out["ours"].append(Fo.fit(d[i], e[i], k[i], ld_o[i])["depth"])
tr, dr, er, kr, _ = L.record()
Fr = L.Fitter(tr)
for i in range(20):
    out["Eureka"].append(Fr.fit(dr[i], er[i], kr[i], ld_o[i])["depth"])
with h5py.File(L.LCD + "SPARTA_reduction-spectroscopic-light-curves.h5") as h:
    ts = h["time"][()]
    ds = np.array([h[f"f_{i:04d}"][()] for i in range(28)])
    es = np.array([h[f"fe_{i:04d}"][()] for i in range(28)])
Fs = L.Fitter(ts)
sp_all = []
for i in range(28):
    kk = np.isfinite(ds[i]) & np.isfinite(es[i])
    sp_all.append(Fs.fit(ds[i], es[i], kk, ld_o[min(i, 19)])["depth"])
with h5py.File(L.Z + "Figure2_Spectra/spectra/SPARTA-wasp39b-spectrum.h5") as h:
    sw, sd = h["wavelength"][()], h["dppm"][()]
o = np.argsort(sw)
print("SPARTA channel order check: fitted depth (ours fit) vs SPARTA spectrum sorted, first 10:")
print(np.round(sp_all[:10]), np.round(sd[o][:10]))
print("corr fitted vs sorted spectrum (28):", np.corrcoef(sp_all, sd[o])[0, 1])
out["SPARTA"] = sp_all[:20]
with h5py.File(L.LCD + "Tiberius_reduction-spectroscopic-light-curves.h5") as h:
    tt = h["time"][()] - 240000.5  # BJD - 2160000 -> BMJD, checked below on the model minimum
    dt_ = h["wb_flux"][()]
    et = h["wb_flux_error"][()]
    mt = h["wb_best_fit_model"][()]
    cw = h["central_wavelength"][()]
good = np.isfinite(dt_).all(axis=0) & (et > 0).all(axis=0)
wt, we_ = dt_[:20, :].mean(axis=0), np.sqrt((et[:20] ** 2).sum(axis=0)) / 20
chi = []
for sh in np.arange(-6, 6.01, 0.25):
    chi.append(L.Fitter(tt + sh / 1440).fit(wt, we_, good, ld_o[3])["chi2"])
sh = np.arange(-6, 6.01, 0.25)[int(np.argmin(chi))]
print(f"Tiberius time: best shift {sh:+.2f} min against our orbit (summed channels 0-19); applied")
tt = tt + sh / 1440
Ft = L.Fitter(tt)
for i in range(20):
    kk = np.isfinite(dt_[i]) & np.isfinite(et[i]) & (et[i] > 0)
    out["Tiberius"].append(Ft.fit(dt_[i], et[i], kk, ld_o[i])["depth"])
print("Tiberius central wavelengths 0-19:", cw[:20])
res = pd.DataFrame(out)
res.insert(0, "wave", e1.wave)
res["pub_Eureka"] = e1.pub
res.to_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp10_three.csv", index=False)
pd.set_option("display.width", 200)
print(res.round(0).to_string())
epub = e1.epub.to_numpy()
for a, b in (
    ("ours", "Eureka"),
    ("ours", "SPARTA"),
    ("ours", "Tiberius"),
    ("Eureka", "SPARTA"),
    ("Eureka", "Tiberius"),
    ("SPARTA", "Tiberius"),
    ("pub_Eureka", "Eureka"),
):
    x = res[a] - res[b]
    w = 1 / epub**2
    off = np.sum(w * x) / np.sum(w)
    r = (x - off) / epub
    print(
        f"{a:10s}-{b:9s} offset {off:+5.0f}; ch0-6 post-offset (published err): {np.round(r[:7].to_numpy(), 2)}; "
        f"mean ch1-4 {r[1:5].mean():+.2f}"
    )

# LD in Kipping q-space on the record LCs, our orbit
q = np.loadtxt(L.Z + "Eureka!_ECF_files/WASP39b_KippingLD_spectra.txt")[:20]
print("LD step, record LCs: q-space free (record prior) minus our fixed LD; and u-space version from exp1")
for i in range(7):
    base = Fr.fit(dr[i], er[i], kr[i], ld_o[i])
    kk = kr[i]
    y, s = dr[i] / np.nanmedian(dr[i][kk]), er[i] / np.nanmedian(dr[i][kk])
    tf = tr[kk][0]
    dtt = tr - tr.mean()

    def model(x):
        """Full light-curve model for parameter vector x (rp, c0, c1, q1, q2, r0, r1)."""
        u1, u2 = L.kipping_to_quad(x[3], x[4])
        return x[1] * (1 + x[2] * dtt) * (1 + x[5] * np.exp(-x[6] * (tr - tf))) * Fr.transit(x[0], [u1, u2])

    def resid(x):
        """Weighted residuals within the keep mask plus the Kipping-q prior terms."""
        return np.concatenate([(y - model(x))[kk] / s[kk], (x[3:5] - q[i]) / 0.1])

    best = None
    for r1 in (base["r1"], 15.0, 60.0):
        sol = least_squares(
            resid,
            [base["rp"], 1.0, 0.0, q[i, 0], q[i, 1], base["r0"], r1],
            bounds=([0.05, 0.5, -1, 0, 0, -0.05, 5], [0.3, 1.5, 1, 1, 1, 0.05, 100]),
            x_scale="jac",
            xtol=1e-12,
            ftol=1e-12,
            gtol=1e-12,
        )
        if best is None or sol.cost < best.cost:
            best = sol
    dq = best.x[0] ** 2 * 1e6 - base["depth"]
    print(
        f"ch{i} {e1.wave[i]:.3f}: q-space {dq:+.0f} ppm (q1 {best.x[3]:.3f}, q2 {best.x[4]:.3f}); "
        f"u-space {e1.rec_ldfree[i] - e1.rec[i]:+.0f} ppm"
    )
