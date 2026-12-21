"""Tables and log from grid_<planet>.pkl: white-light settling, ramp-vs-no-ramp BIC per cut, plateau, and the
per-bin depth change of every treatment against the least-squares control at production settings."""
import pickle
import numpy as np
import pandas as pd
from lib import VISITS

X0 = 7.5


def hz(a, b, na, nb):
    """Variance of the change between two nested fits (Hausman), floored by the count of removed points."""
    return np.maximum(np.abs(a**2 - b**2), b**2 * abs(nb / na - 1))


def bic(chi2, n, k):  # error scale free per model: N ln(chi2/N) + k ln N
    return n * np.log(chi2 / n) + k * np.log(n)


def shape_fit(wave, d, sd, esci):
    """Delta = a + b x + c x^2 (x = lambda - 7.5 um), weights 1/err_sci^2; parameter error: the larger of the one
    propagated from sd (Hausman per-bin error of the change) and the one from the residual scatter. Also linear only."""
    out = {}
    x = wave - X0
    for deg, tag in ((1, "lin"), (2, "quad")):
        A = np.vander(x, deg + 1, increasing=True)
        W = np.diag(1 / esci**2)
        M = np.linalg.inv(A.T @ W @ A) @ A.T @ W
        p = M @ d
        C = M @ np.diag(sd**2) @ M.T
        res = d - A @ p
        # empirical: the usual weighted-fit error from the residual scatter about the polynomial
        Ce = np.linalg.inv(A.T @ W @ A) * np.sum(res**2 / esci**2) / max(len(d) - deg - 1, 1)
        e = np.maximum(np.sqrt(np.diag(C)), np.sqrt(np.diag(Ce)))
        out[f"{tag}_offset"], out[f"{tag}_offset_err"] = p[0], e[0]
        out[f"{tag}_slope"], out[f"{tag}_slope_err"] = p[1], e[1]
        if deg == 2:
            out["curv"], out["curv_err"] = p[2], e[2]
    A = np.vander(x, 2, increasing=True)
    out["spec_slope_err"] = float(np.sqrt(np.linalg.inv(A.T @ np.diag(1 / esci**2) @ A)[1, 1]))
    out["slope_in_spec_sigma"] = out["lin_slope"] / out["spec_slope_err"]
    out["chi2_vs_noise"] = float(np.mean((d / np.maximum(sd, 1e-3)) ** 2))  # 1: the change is chance alone
    m = np.sum(d / esci**2) / np.sum(1 / esci**2)
    out["shape_rms_in_err"] = float(np.sqrt(np.mean(((d - m) / esci) ** 2)))
    out["max_abs_in_err"] = float(np.max(np.abs(d / esci)))
    return out


rows, longrows, envrows, log = [], [], [], []
for p in VISITS:
    g = pickle.load(open(f"grid_{p}.pkl", "rb"))
    wave, esci = g["wave"], g["err_sci"] * 1e6
    dt, prod, rprod = g["dt_s"], g["prod"], g["ramp_prod"]
    ctrl = g["grid"][(prod, rprod)][0]
    dc = np.array([x["depth"] for x in ctrl]) * 1e6
    sc = np.array([x["err"] for x in ctrl]) * 1e6
    floor = shape_fit(wave, dc - g["depth_sci"] * 1e6, np.ones(len(wave)), esci)
    log_floor = (f"  fitter floor (least-squares control minus the science emcee spectrum): offset "
                 f"{floor['lin_offset']:+.0f} ppm, slope {floor['lin_slope']:+.1f} +- {floor['lin_slope_err']:.1f} ppm/um, "
                 f"rms {np.std(dc - g['depth_sci']*1e6):.0f} ppm")
    log.append(f"\n===== {p}: cadence {dt:.3f} s, production cut {prod} integrations ({prod*dt/60:.1f} min), "
               f"ramp {rprod}; science per-bin error median {np.median(esci):.0f} ppm")
    # white-light settling from the first integration and from 144 s
    for cut, c in g["char"].items():
        r0, r1 = c["r0"], c["r1"]
        tau = 1440 / r1
        t100 = tau * np.log(abs(r0) * 1e6 / 100) if abs(r0) * 1e6 > 100 else 0.0
        bn, sb = c["bins_noramp"]
        br, sbr = c["bins_ramp"]
        dB = bic(c["chi2_ramp"], c["n"], 5) - bic(c["chi2_noramp"], c["n"], 3)
        log.append(f"  white, cut {cut}: free-rate ramp r0 {r0*1e6:+.0f} ppm, r1 {r1:.0f}/day (e-fold {tau:.1f} min),"
                   f" falls below 100 ppm after {t100:.0f} min; BIC(ramp)-BIC(no ramp) {dB:.1f}")
        log.append(f"    10-min binned residuals, no ramp (ppm): {np.round(bn[:9]*1e6).astype(int).tolist()} "
                   f"late-bin sigma {sb*1e6:.0f}")
        log.append(f"    10-min binned residuals, ramp    (ppm): {np.round(br[:9]*1e6).astype(int).tolist()} "
                   f"late-bin sigma {sbr*1e6:.0f}")
    log.append(log_floor)
    log.append("  treatment table (white: depth ppm, BIC ramp-no ramp at that cut, first-3-bin max |resid|/sigma, r1)")
    prev = {}
    for (cut, ramp), (chn, w) in sorted(g["grid"].items()):
        d = np.array([x["depth"] for x in chn]) * 1e6
        s = np.array([x["err"] for x in chn]) * 1e6
        delta = d - dc
        nv, nc = chn[0]["n"], ctrl[0]["n"]
        # chained: this treatment -> same cut at the production ramp setting -> production
        mid = g["grid"][(cut, rprod)][0]
        sm = np.array([x["err"] for x in mid]) * 1e6
        sd = np.sqrt(hz(s, sm, nv, nv) + hz(sm, sc, nv, nc))
        sf = shape_fit(wave, delta, sd, esci)
        wn, wr = g["grid"][(cut, False)][1], g["grid"][(cut, True)][1]
        dB = bic(wr["chi2"], wr["n"], 5) - bic(wn["chi2"], wn["n"], 3)
        early = float(np.max(np.abs(w["bins"][:3])) / wr["bin_sigma"])  # scaled by the ramp fit's late-bin scatter
        # no-ramp white depth against the ramp arm at the same cut
        zr = (wn["depth"] - wr["depth"]) / np.sqrt(max(abs(wr["err"]**2 - wn["err"]**2), 1e-14))
        excess = float(np.sqrt(max(np.mean(delta**2 - sd**2), 0.0)))
        r1edge = (w["w_edge_lo"] + w["w_edge_hi"]) if ramp else np.nan
        ch_edge = float(np.mean([x["w_edge_lo"] + x["w_edge_hi"] > 0.5 for x in chn])) if ramp else np.nan
        # admissible: early white residuals flat (< 3 sigma in the first three 10-min bins), and
        # no ramp: the ramp not demanded (BIC ramp - no ramp > -10); ramp: white r1 not piled at a bound (< 0.5)
        # no ramp also: white depth agrees with the ramp arm (|z| < 2) and has stopped drifting (|z| < 3 from the
        # previous cut, the first cut excepted)
        zprev, fstep = 0.0, 0.0
        if ramp in prev:
            wd, we = prev[ramp, "w"]
            fstep = abs(prev[ramp][2] / chn[0]["n"] - 1)
            if fstep >= 0.05:  # a step removing under 5 % of the points is not tested
                zprev = (w["depth"] - wd) / np.sqrt(max(abs(w["err"]**2 - we**2), we**2 * fstep))
        ok = early < 3 and ((not ramp and dB > -10 and abs(zr) < 2 and abs(zprev) < 3) or (ramp and r1edge < 0.5))
        ok = ok or (cut == prod and ramp == rprod)
        tr = f"cut{cut}_{'ramp' if ramp else 'noramp'}"
        rows.append(dict(planet=p, treatment=tr, cut_int=cut, cut_min=round(cut * dt / 60, 1), ramp=ramp,
                         production=(cut == prod and ramp == rprod), admissible=ok,
                         white_depth=w["depth"] * 1e6, white_depth_err=w["err"] * 1e6, white_dBIC_ramp=dB,
                         white_early_max_sigma=early, white_noramp_minus_ramp_z=zr, white_z_from_previous_cut=zprev,
                         excess_rms_ppm=excess, excess_rms_in_err=excess / np.median(esci), white_r1=w["r1"], white_r1_edge_weight=r1edge,
                         frac_channels_r1_at_edge=ch_edge, **sf))
        log.append(f"   {tr:>16} {cut*dt/60:6.1f} min  white {w['depth']*1e6:8.0f}+-{w['err']*1e6:3.0f}  dBIC {dB:8.1f}"
                   f"  early {early:4.1f}  r1 {w['r1']:5.1f} edge {r1edge:4.2f}  | spec dOff {sf['lin_offset']:+6.0f}"
                   f"+-{sf['lin_offset_err']:3.0f} slope {sf['lin_slope']:+6.1f}+-{sf['lin_slope_err']:4.1f} ppm/um"
                   f" ({sf['slope_in_spec_sigma']:+.1f} sig_spec) curv {sf['curv']:+5.1f}+-{sf['curv_err']:4.1f} shape-rms {sf['shape_rms_in_err']:.2f} err chi2/n(noise) {sf['chi2_vs_noise']:.1f} excess {excess:.0f} ppm zr {zr:+.1f}"
                   f"  {'OK' if ok else '--'}")
        for i in range(len(wave)):
            longrows.append(dict(planet=p, treatment=tr, cut_int=cut, cut_min=round(cut * dt / 60, 1), ramp=ramp,
                                 admissible=ok, wave_um=wave[i], depth_change_ppm=delta[i], change_err_ppm=sd[i],
                                 sci_err_ppm=esci[i], smooth_change_ppm=sf["curv"] * (wave[i] - X0) ** 2 + sf["quad_slope"] * (wave[i] - X0)
                                 + sf["quad_offset"]))
        # plateau (per arm): change from the previous cut, against sqrt(s_cut^2 - s_prev^2)
        if ramp in prev and fstep >= 0.05:
            dp, sp, npv = prev[ramp]
            f = abs(npv / chn[0]["n"] - 1)
            z = (d - dp) / np.sqrt(np.maximum(np.abs(s**2 - sp**2), sp**2 * f))
            zw = zprev
            log.append(f"   {'':>16} plateau vs previous cut ({'ramp' if ramp else 'no ramp'}): mean change "
                       f"{np.mean(d-dp):+.0f} ppm, |z|>2 in {np.sum(np.abs(z)>2)}/{len(z)} bins, mean z {np.mean(z):+.2f};"
                       f" white z {zw:+.2f}")
        prev[ramp] = (d, s, chn[0]["n"])
        prev[ramp, "w"] = (w["depth"], w["err"])
    # orbit bound
    for (cut, ramp), (orb, chn) in sorted(g["orbit_bound"].items()):
        d = np.array([x["depth"] for x in chn]) * 1e6
        d0 = np.array([x["depth"] for x in g["grid"][(cut, ramp)][0]]) * 1e6
        sf = shape_fit(wave, d - d0, np.full(len(d), 1.0), esci)
        log.append(f"  orbit refit at cut {cut} ramp {ramp}: t0 {(orb['t0']-g['orb']['t0'])*86400:+.0f} s,"
                   f" a {orb['a']:.3f}, inc {orb['inc']:.2f}; spectrum moves offset {sf['lin_offset']:+.0f}"
                   f" ppm, slope {sf['lin_slope']:+.1f} ppm/um vs fixed orbit")
    # envelope over admissible treatments
    sub = [r for r in longrows if r["planet"] == p and r["admissible"]]
    df = pd.DataFrame(sub)
    for wv, gg in df.groupby("wave_um"):
        dd = gg.depth_change_ppm.to_numpy()
        ee = gg.change_err_ppm.to_numpy()
        sm = gg.smooth_change_ppm.to_numpy()
        envrows.append(dict(planet=p, wave_um=wv, n_treatments=len(dd), change_min_ppm=dd.min(),
                            change_max_ppm=dd.max(), half_range_ppm=(dd.max() - dd.min()) / 2,
                            change_std_ppm=dd.std(ddof=1) if len(dd) > 1 else 0.0,
                            excess_rms_ppm=float(np.sqrt(max(np.mean(dd**2 - ee**2), 0.0))),
                            smooth_min_ppm=sm.min(), smooth_max_ppm=sm.max(),
                            sci_err_ppm=gg.sci_err_ppm.iloc[0]))
    A = pd.DataFrame([r for r in rows if r["planet"] == p and r["admissible"]])
    log.append(f"  admissible: {A.treatment.tolist()}")
    log.append(f"  spread over admissible: offset {A.lin_offset.min():+.0f} to {A.lin_offset.max():+.0f} ppm; "
               f"slope {A.lin_slope.min():+.1f} to {A.lin_slope.max():+.1f} ppm/um; curvature {A.curv.min():+.1f} to "
               f"{A.curv.max():+.1f} ppm/um^2; shape rms up to {A.shape_rms_in_err.max():.2f} err; spectrum's own slope error "
               f"{A.spec_slope_err.iloc[0]:.1f} ppm/um")
    R = A[A.ramp == rprod]
    log.append(f"  spread over admissible, production ramp setting only ({rprod}): offset {R.lin_offset.min():+.0f} to "
               f"{R.lin_offset.max():+.0f} ppm; slope {R.lin_slope.min():+.1f} to {R.lin_slope.max():+.1f} ppm/um")
pd.DataFrame(rows).to_csv("treatments_summary.csv", index=False, float_format="%.4g")
pd.DataFrame(longrows).to_csv("depth_changes_per_bin.csv", index=False, float_format="%.5g")
pd.DataFrame(envrows).to_csv("envelope_admissible.csv", index=False, float_format="%.5g")
open("analyse.log", "w").write("\n".join(log) + "\n")
print("\n".join(log))
