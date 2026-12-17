"""Fisher test of a fixed planet mass, from the finite-difference solves of fd_solve.py.

Usage: fisher.py JOBS_JSON OUT_DIR OBS_NPZ CONFIG_JSON TAG RUN_DIR

RUN_DIR holds nautilus_posterior.npz: its weighted covariance of the sampled parameters and the integrated offsets
gives a second estimate of the shift, dtheta = Sigma_post A^T a_m d, robust to directions the data leave flat.

Writes OUT_DIR/fisher_<TAG>.json and prints the tables. Sign convention: the true mass is M0 e^d (d = +1 sigma,
heavier), the fit holds M0; the data then carry mu(theta*, d) and the fixed-mass fit moves theta by
dtheta = F^-1 A^T a_m d (A, a_m: the Jacobians whitened by the data sigma). A lighter truth flips every sign.

Parameters: the sampled ones plus the integrated offsets (exact indicator columns, flat priors). Uniform priors add no
curvature; the "box" variant adds 12 / width^2 per sampled parameter (the variance of the uniform prior) as a stated
regularisation of the flat directions.
"""

import json
import sys
from pathlib import Path

import numpy as np

CO2_BAND, SO2_BAND = (4.20, 4.45), (3.95, 4.15)
PPM = 1e-6
REPORT = (
    "s_o",
    "lnZ",
    "c_o",
    "Tirr",
    "log10kappa",
    "log10gamma",
    "Tint",
    "lnKzz",
    "lnR0",
    "log10kappa_cloud",
    "cloud_alpha",
    "log10X_mie",
    "log10r_mie",
)


def load(out, i):
    """Load the result of job i."""
    return dict(np.load(out / f"job_{i:03d}.npz", allow_pickle=False))


def main():
    """Build the Fisher matrices, write the JSON and print the tables."""
    jobs_p, out, obs_p, cfg_p, tag = (
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        Path(sys.argv[3]),
        Path(sys.argv[4]),
        sys.argv[5],
    )
    S_post = posterior_cov(Path(sys.argv[6]))
    spec = json.loads(jobs_p.read_text())
    cfgj = json.loads(cfg_p.read_text())
    names, kinds, psd = spec["names"], spec["kinds"], np.asarray(spec["post_sd"])
    sig_m = float(spec["lnM_sigma"])
    with np.load(obs_p) as z:
        depth, sigma, wl, group = z["depth"], z["sigma"], z["wl"], z["group"]
    groups = list(cfgj["instrument_groups"])
    ref_g = cfgj["offset_reference"]
    off_groups = [g for g in groups if g != ref_g]
    ref = load(out, 0)
    if not np.array_equal(ref["theta"], np.asarray(spec["jobs"][0]["theta"])):
        raise SystemExit("job_000 is not this job list's reference: a stale file")
    if not ref["ok"]:
        raise SystemExit("the reference did not certify cold")
    mu0 = ref["mu"]
    res = {"tag": tag, "row": spec["row"], "row_logL_run": spec["row_logL"], "ref_logL_cold": float(ref["logL"])}

    # ---- Jacobian columns (per unit parameter, in depth) ----
    by = {}  # (param, delta) -> mu
    bad = []
    for j in spec["jobs"][1:]:
        f = out / f"job_{j['id']:03d}.npz"
        if not f.exists():
            bad.append((j["label"], "missing"))
            continue
        r = load(out, j["id"])
        if not (np.array_equal(r["theta"], np.asarray(j["theta"])) and float(r["dlnM_all"]) == float(j["dlnM_all"])):
            raise SystemExit(f"{f} was made for another point than job {j['id']} ({j['label']}): a stale file")
        if not r["ok"]:
            bad.append(
                (j["label"], f"not certified (conv {bool(r['conv'])}, tp {bool(r['tp_ok'])}, acc {int(r['acc'])})")
            )
            continue
        by[(j["param"], round(float(j["delta"]), 12))] = r["mu"]
    rt = np.load(out / "rt_000.npz")
    if not np.array_equal(rt["theta0"], ref["theta"]):
        raise SystemExit("rt_000 was made at another reference: a stale file")
    rt_d0 = float(np.abs(rt["mu0"] - mu0).max() / PPM)
    for p, d, m in zip(rt["params"], rt["deltas"], rt["mu"]):
        by[(str(p), round(float(d), 12))] = m
    res["uncertified_or_missing"] = bad
    res["rt_path_vs_solve_max_ppm"] = rt_d0

    def central(p, h):
        kp, km = (p, round(h, 12)), (p, round(-h, 12))
        if kp in by and km in by:
            return (by[kp] - by[km]) / (2 * h)
        return None

    def steps_of(p):
        return sorted({abs(d) for (q, d) in by if q == p})

    cols = {}
    for p in list(names) + ["lnM_rt", "lnM_all"]:
        cols[p] = {h: central(p, h) for h in steps_of(p)}
        cols[p] = {h: v for h, v in cols[p].items() if v is not None}

    res["fd_steps_available"] = {p: sorted(cols[p]) for p in cols}
    res["single_step_params"] = [p for p in cols if len(cols[p]) == 1]

    # ---- noise floor: tiny steps against the FD slope ----
    noise = {}
    for j in spec["jobs"]:
        if not j.get("tiny"):
            continue
        p, h = j["param"], float(j["delta"])
        if (p, round(h, 12)) not in by:
            continue
        d_tiny = (by[(p, round(h, 12))] - mu0) / sigma
        hs = sorted(cols[p])
        lin = cols[p][hs[0]] * h / sigma if hs else np.full_like(sigma, np.nan)
        noise[p] = {
            "step": h,
            "rms_change_sigma": float(np.sqrt(np.mean(d_tiny**2))),
            "rms_linear_prediction_sigma": float(np.sqrt(np.mean(lin**2))),
            "rms_residual_sigma": float(np.sqrt(np.mean((d_tiny - lin) ** 2))),
            "max_abs_change_ppm": float(np.abs(by[(p, round(h, 12))] - mu0).max() / PPM),
        }
    res["noise_floor"] = noise

    O = np.stack([(group == g).astype(float) * PPM for g in off_groups], axis=1)  # per ppm of offset
    all_names = list(names) + [f"offset_{g}" for g in off_groups]
    lo, hi = np.asarray(cfgj["inferred_param_prior_lo"]), np.asarray(cfgj["inferred_param_prior_hi"])
    box = np.concatenate([12.0 / (hi - lo) ** 2, np.zeros(len(off_groups))])

    def pick(p, which):
        hs = sorted(cols[p])
        if not hs:
            return None, None
        if which == "small":
            return cols[p][hs[0]], hs[0]
        if which == "large":
            return cols[p][hs[-1]], hs[-1]
        h = min(hs, key=lambda x: abs(x - which))
        return cols[p][h], h

    # step sets: small and large FD steps for the chemistry/T-P columns; RT columns at 0.25 and 0.5 sd
    sets = {"A_small": {"chem": "small", "rt": 0.25, "m": 0.25}, "B_large": {"chem": "large", "rt": 0.5, "m": 0.5}}
    tp_grad = t1bar_gradient(names, cfgj, np.asarray(ref["theta"], float))
    res["T1bar_ref_K"] = float(tp_grad[0])
    out_sets = {}
    for sname, sset in sets.items():
        J, used = [], {}
        for p, k in zip(names, kinds):
            if k in ("chem", "tp"):
                c, h = pick(p, sset["chem"])
            else:
                c, h = pick(p, sset["rt"] * psd[names.index(p)])
            if c is None:
                raise SystemExit(f"no usable central difference for {p}")
            J.append(c)
            used[p] = h
        J = np.concatenate([np.stack(J, axis=1), O], axis=1)
        A = J / sigma[:, None]
        variants = {}
        for mv in ("lnM_rt", "lnM_all"):
            if not cols[mv]:
                continue
            jm, hm = pick(mv, sset["m"] * sig_m)
            used[mv] = hm
            exact = {s: by.get((mv, round(s * sig_m, 12))) for s in (+1, -1)}
            variants[mv] = analyse(
                A, jm / sigma, sig_m, all_names, psd, box, tp_grad, exact, mu0, sigma, wl, jm, S_post
            )
        F = A.T @ A
        D = np.concatenate([psd, np.ones(len(off_groups)) * 30.0])  # scale offsets by a ~30 ppm width
        ev = np.linalg.eigvalsh(D[:, None] * F * D[None, :])
        # Sigma_post^1/2 F Sigma_post^1/2: ~1 where the posterior is the local Gaussian; >>1 where the posterior is
        # wider than the local curvature allows (a curved degeneracy, or a Jacobian that changes across the posterior)
        Ls = np.linalg.cholesky(S_post + 1e-300 * np.eye(len(S_post)))
        ev_pf = np.linalg.eigvalsh(Ls.T @ F @ Ls)
        out_sets[sname] = {
            "steps": {k: float(v) for k, v in used.items()},
            "variants": variants,
            "eig_postcov_times_fisher": ev_pf.tolist(),
            "fisher_eig_scaled_by_post_sd": ev.tolist(),
            "cond": float(ev.max() / max(ev.min(), 1e-300)),
        }
    res["sets"] = out_sets
    res["chi2_ref_offsets_profiled"] = chi2_offsets(mu0, depth, sigma, O)
    Path(out / f"fisher_{tag}.json").write_text(json.dumps(res, indent=1, default=float))
    print_tables(res, all_names, psd)


def posterior_cov(run):
    """Weighted covariance of [theta, integrated offsets] over the rows with finite nuisance draws."""
    with np.load(run / "nautilus_posterior.npz") as d:
        th, lw = np.asarray(d["theta"], float), d["log_w"]
        nu = np.asarray(d["nuisance"], float) if "nuisance" in d.files else np.zeros((len(lw), 0))
    X = np.concatenate([th, nu], axis=1)
    ok = np.all(np.isfinite(X), axis=1)
    w = np.exp(lw[ok] - lw[ok].max())
    w /= w.sum()
    X = X[ok]
    m = w @ X
    return ((X - m) * w[:, None]).T @ (X - m)


def chi2_offsets(mu, depth, sigma, O):
    """Chi-square of a model against the data with the offsets profiled out."""
    r = (depth - mu) / sigma
    Ow = O / sigma[:, None]
    c, *_ = np.linalg.lstsq(Ow, r, rcond=None)
    return float(np.sum((r - Ow @ c) ** 2))


def t1bar_gradient(names, cfgj, th):
    """T(1 bar) at th and its gradient in theta (central differences of the analytic profile)."""
    from retrieval_framework.nautilus_report import tp_curve

    p = np.array([float(cfgj["tp_deep_p_bar"])])
    T0 = float(tp_curve(th, names, cfgj, p)[0])
    g = np.zeros(len(names))
    for j, n in enumerate(names):
        if n not in ("Tirr", "log10kappa", "log10gamma", "Tint"):
            continue
        h = 1e-4 * max(1.0, abs(th[j]))
        a, b = th.copy(), th.copy()
        a[j] += h
        b[j] -= h
        g[j] = (float(tp_curve(a, names, cfgj, p)[0]) - float(tp_curve(b, names, cfgj, p)[0])) / (2 * h)
    return np.concatenate([[T0], g])


def analyse(A, am, sig_m, all_names, psd, box, tp_grad, exact, mu0, sigma, wl, jm, S_post):
    """Fisher shift of theta for a +1 sigma mass, its significance, and the exact-response band means."""
    n_s = len(psd)
    dpc = S_post @ (A.T @ am) * sig_m
    out = {
        "shift_postcov": dict(zip(all_names, dpc.tolist())),
        "shift_postcov_over_post_sd": dict(zip(all_names, (dpc / np.sqrt(np.diag(S_post))).tolist())),
        "T1bar_shift_postcov_K": float(tp_grad[1:] @ dpc[:n_s]),
    }
    for prior in ("none", "box"):
        F = A.T @ A + np.diag(box if prior == "box" else np.zeros_like(box))
        Fi = np.linalg.inv(F)
        b = A.T @ am
        dth = Fi @ b * sig_m
        s_fix = np.sqrt(np.diag(Fi))
        Fa = np.block([[F, b[:, None]], [b[None, :], np.array([[am @ am + 1.0 / sig_m**2]])]])
        s_free = np.sqrt(np.diag(np.linalg.inv(Fa)))[:-1]
        chi_fixed = float((am @ am) * sig_m**2)
        Ao = A[:, n_s:]
        po = Ao @ np.linalg.lstsq(Ao, am, rcond=None)[0]
        chi_off = float(((am - po) @ (am - po)) * sig_m**2)
        chi_all = float((am @ am - b @ Fi @ b) * sig_m**2)
        out[prior] = {
            "dchi2_all_fixed": chi_fixed,
            "dchi2_offsets_refit": chi_off,
            "dchi2_all_refit": chi_all,
            "shift": dict(zip(all_names, dth.tolist())),
            "shift_over_fisher_sigma": dict(zip(all_names, (dth / s_fix).tolist())),
            "shift_over_post_sd": dict(zip(all_names[:n_s], (dth[:n_s] / psd).tolist())),
            "fisher_sigma_mass_fixed": dict(zip(all_names, s_fix.tolist())),
            "fisher_sigma_mass_free": dict(zip(all_names, s_free.tolist())),
            "inflation": dict(zip(all_names, (s_free / s_fix).tolist())),
            "post_sd_over_fisher_sigma": dict(zip(all_names[:n_s], (psd / s_fix[:n_s]).tolist())),
            "T1bar_shift_K": float(tp_grad[1:] @ dth[:n_s]),
            "T1bar_fisher_sigma_K": float(np.sqrt(tp_grad[1:] @ Fi[:n_s, :n_s] @ tp_grad[1:])),
        }
    # nonlinearity of the mass response and band means at +-1 sigma
    lin = jm * sig_m
    out["exact_response"] = {}
    for s, m in exact.items():
        if m is None:
            continue
        d = m - mu0
        r = {
            "whitened_norm_exact": float(np.linalg.norm(d / sigma)),
            "whitened_norm_linear": float(np.linalg.norm(lin / sigma)),
            "rel_diff_exact_vs_linear": float(np.linalg.norm((d - s * lin) / sigma) / np.linalg.norm(lin / sigma)),
            "dchi2_all_fixed_exact": float(np.sum((d / sigma) ** 2)),
        }
        for bn, (a, bb) in (("CO2", CO2_BAND), ("SO2", SO2_BAND)):
            m_b = (wl >= a) & (wl <= bb)
            r[f"{bn}_band_mean_ppm"] = float(d[m_b].mean() / PPM)
            r[f"{bn}_band_mean_over_band_sigma"] = float(d[m_b].mean() / (np.sqrt(np.sum(sigma[m_b] ** 2)) / m_b.sum()))
            r[f"{bn}_bins"] = int(m_b.sum())
        out["exact_response"]["+1sigma" if s > 0 else "-1sigma"] = r
    return out


def print_tables(res, all_names, psd):
    """Print the summary tables."""
    print(
        f"row {res['row']}: run log L {res['row_logL_run']:.3f}, cold {res['ref_logL_cold']:.3f}; chi2 at profiled "
        f"offsets {res['chi2_ref_offsets_profiled']:.1f}; RT path vs solve {res['rt_path_vs_solve_max_ppm']:.2e} ppm"
    )
    print("not used:", res["uncertified_or_missing"])
    print("parameters with one usable step pair (step check vacuous):", res["single_step_params"])
    print("noise floor:", json.dumps(res["noise_floor"]))
    for sname, s in res["sets"].items():
        print(
            f"\n== step set {sname}: cond {s['cond']:.3g}; "
            f"eig (post-sd scaled) {np.round(s['fisher_eig_scaled_by_post_sd'], 3)}"
        )
        print("   steps:", {k: round(v, 5) for k, v in s["steps"].items()})
        print("   eig of Sigma_post^1/2 F Sigma_post^1/2:", np.round(s["eig_postcov_times_fisher"], 3))
        for mv, v in s["variants"].items():
            for prior in ("none", "box"):
                r = v[prior]
                print(
                    f"-- {mv}, prior curvature {prior}: dchi2 fixed {r['dchi2_all_fixed']:.2f}, offsets refit "
                    f"{r['dchi2_offsets_refit']:.2f}, all refit {r['dchi2_all_refit']:.3f}; T(1bar) shift "
                    f"{r['T1bar_shift_K']:+.1f} K (Fisher sigma {r['T1bar_fisher_sigma_K']:.1f} K)"
                )
                print(
                    f"   {'param':18s} {'shift':>10s} {'/Fsig':>7s} {'/postsd':>8s} {'Fsig_fix':>10s} "
                    f"{'Fsig_free':>10s} "
                    f"{'infl':>6s} {'postsd/Fsig':>11s}"
                )
                for n in [x for x in REPORT if x in all_names] + [x for x in all_names if x.startswith("offset_")]:
                    ps = r["shift_over_post_sd"].get(n, float("nan"))
                    pf = r["post_sd_over_fisher_sigma"].get(n, float("nan"))
                    print(
                        f"   {n:18s} {r['shift'][n]:+10.4g} {r['shift_over_fisher_sigma'][n]:+7.3f} {ps:+8.3f} "
                        f"{r['fisher_sigma_mass_fixed'][n]:10.4g} {r['fisher_sigma_mass_free'][n]:10.4g} "
                        f"{r['inflation'][n]:6.3f} {pf:11.3f}"
                    )
            print(
                "   posterior-covariance shift (/post sd): "
                + ", ".join(f"{n} {v['shift_postcov_over_post_sd'][n]:+.3f}" for n in REPORT if n in all_names)
                + f"; T(1bar) {v['T1bar_shift_postcov_K']:+.1f} K"
            )
            for k, e in v["exact_response"].items():
                print(
                    f"   exact {mv} {k}: dchi2 {e['dchi2_all_fixed_exact']:.2f}, rel diff vs linear "
                    f"{e['rel_diff_exact_vs_linear']:.3f}; CO2 {e['CO2_band_mean_ppm']:+.1f} ppm "
                    f"({e['CO2_band_mean_over_band_sigma']:+.2f} band sigma, {e['CO2_bins']} bins), "
                    f"SO2 {e['SO2_band_mean_ppm']:+.1f} ppm "
                    f"({e['SO2_band_mean_over_band_sigma']:+.2f}, {e['SO2_bins']} bins)"
                )


if __name__ == "__main__":
    main()
