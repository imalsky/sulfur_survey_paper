"""Step 3: emcee posterior medians for the limb-darkening treatments the paper states, on our NRS2 light curves.

usage: s3_sampler.py ARM NPROC [inject]   (writes logs/sampled_<ARM>[_inject].csv and appends logs/s3_sampler.log)

Arms (orbit fixed at Table A1 of Ashtari et al. 2026; rp, c0, c1, scatter_mult free as in our Stage 5 file:
rp N(0.11802, 0.01), c0 N(1, 0.05), c1 N(0, 0.01), scatter_mult N(1.1, 1)):
  fixed_mps2  u1, u2 fixed at the MPS-ATLAS set 2 node (Sec. 2.4 read as fixed; the control of the estimator)
  u01         u1, u2 free, uniform 0-1, walkers started at 0.2 (Fig. A2 caption, "fitted freely ... U(0, 1)")
  n005, n010, n020  u1, u2 free, normal priors centred at the MPS-ATLAS set 2 node with width 0.05, 0.10, 0.20
              (Sec. 2.4, "applied as priors"; the width is not stated), unbounded as in Eureka!'s 'N' prior
inject: the light curves are replaced by a noiseless transit with our base least-squares depth, Table A1 orbit,
our Stage 4 coefficients and our base c0, c1, plus white noise at each channel's base residual scatter
(one draw per channel); the output then measures the estimator's bias against the injected depth.
"""

import multiprocessing
import sys

import batman
import emcee
import numpy as np
import pandas as pd

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

SEED = 20261219
NWALKERS, NBURN, NSTEPS = 50, 2000, 4000
ARMS = {"fixed_mps2": None, "u01": "U", "n005": 0.05, "n010": 0.10, "n020": 0.20}


def run(args):
    ch, arm, t, f, e, u_model, u_start = args
    orbit = fl.TABLE_A1
    p = batman.TransitParams()
    for k in ("t0", "per", "inc", "ecc", "w"):
        setattr(p, k, orbit[k])
    p.a, p.rp, p.limb_dark, p.u = orbit["a"], 0.118, "quadratic", list(u_model)
    m = batman.TransitModel(p, t)
    tl = t - t.mean()
    free_u = ARMS[arm] is not None

    def lnprob(x):
        rp, c0, c1, sm = x[:4]
        if sm <= 0:
            return -np.inf
        lp = -0.5 * (((rp - 0.11802) / 0.01) ** 2 + ((c0 - 1) / 0.05) ** 2 + (c1 / 0.01) ** 2 + ((sm - 1.1) / 1) ** 2)
        if free_u:
            u1, u2 = x[4:6]
            if ARMS[arm] == "U":
                if not (0 <= u1 <= 1 and 0 <= u2 <= 1):
                    return -np.inf
            else:
                s = ARMS[arm]
                lp -= 0.5 * (((u1 - u_model[0]) / s) ** 2 + ((u2 - u_model[1]) / s) ** 2)
            p.u = [u1, u2]
        p.rp = rp
        mod = m.light_curve(p) * (c0 + c1 * tl)
        return lp - 0.5 * np.sum(((f - mod) / (sm * e)) ** 2) - len(f) * np.log(sm)

    # start: a least-squares solution at the stated start for the coefficients
    fit = fl.Fitter.__new__(fl.Fitter)
    fit.t, fit.f, fit.e, fit.tl, fit.quad, fit.p, fit.m = t, f, e, tl, False, p, m
    fit.u = np.array(u_start if free_u else u_model, float)
    v = fit.fit(free_u=free_u, u0=u_start if free_u else None)
    p.u = list(u_model)
    sm0 = np.sqrt(v["chi2"] / (v["n"] - v["k"]))
    x0 = [v["rp"], v["c0"], v["c1"], sm0]
    step = [1e-4, 1e-5, 1e-5, 0.01]
    if free_u:
        x0 += [v["u1"], v["u2"]]
        step += [0.01, 0.01]
    rng = np.random.default_rng(SEED + ch)
    w0 = np.array(x0) + np.array(step) * rng.standard_normal((NWALKERS, len(x0)))
    if free_u and ARMS[arm] == "U":
        w0[:, 4:6] = np.clip(w0[:, 4:6], 1e-3, 1 - 1e-3)
    sampler = emcee.EnsembleSampler(NWALKERS, len(x0), lnprob)
    sampler.random_state = np.random.RandomState(SEED + ch).get_state()
    sampler.run_mcmc(w0, NBURN + NSTEPS)
    chain = sampler.get_chain(discard=NBURN, flat=True)
    rp16, rp50, rp84 = np.percentile(chain[:, 0], [16, 50, 84])
    try:
        tau = float(np.max(sampler.get_autocorr_time(discard=NBURN, quiet=True)))
    except Exception:
        tau = np.nan
    row = {
        "ch": ch,
        "lsq_rp": v["rp"],
        "rp50": rp50,
        "rp16": rp16,
        "rp84": rp84,
        "tau_max": tau,
        "sm50": float(np.median(chain[:, 3])),
    }
    if free_u:
        row.update({"u1_50": float(np.median(chain[:, 4])), "u2_50": float(np.median(chain[:, 5]))})
    return row


def main():
    arm, nproc = sys.argv[1], int(sys.argv[2])
    inject = len(sys.argv) > 3 and sys.argv[3] == "inject"
    lc = fl.load()
    prod = fl.production()
    _, de, ee = fl.reference("NRS2", "EurTD")
    ld = pd.read_csv(fl.HERE / "logs" / "ld_coeffs.csv")
    u_mps2 = ld[["mps2_node_u1", "mps2_node_u2"]].to_numpy()
    base = pd.read_csv(fl.HERE / "logs" / "case_base.csv")
    jobs = []
    rng = np.random.default_rng(SEED)
    inj_d = None
    for ch in range(len(prod)):
        ft = fl.Fitter(lc, ch, lc["ld_quad"][ch])
        t, f, e = ft.t, ft.f, ft.e
        if inject:
            v = fl.Fitter(lc, ch, lc["ld_quad"][ch], orbit=fl.TABLE_A1).fit()
            ft2 = fl.Fitter(lc, ch, lc["ld_quad"][ch], orbit=fl.TABLE_A1)
            clean = ft2.model(v)
            scatter = np.std(f - clean)
            f = clean + scatter * rng.standard_normal(len(f))
            e = np.full_like(e, scatter / 1.1)
            inj_d = (inj_d or []) + [v["rp"] ** 2 * 1e6]
        jobs.append((ch, arm, t, f, e, u_mps2[ch], (0.2, 0.2) if arm == "u01" else u_mps2[ch]))
    with multiprocessing.Pool(nproc) as pool:
        rows = sorted(pool.map(run, jobs, chunksize=1), key=lambda r: r["ch"])
    df = pd.DataFrame(rows)
    df["wave"] = prod.wave
    df["d50"] = df.rp50**2 * 1e6
    df["e"] = 2 * df.rp50 * 0.5 * (df.rp84 - df.rp16) * 1e6
    df["d_lsq"] = df.lsq_rp**2 * 1e6
    tag = arm + ("_inject" if inject else "")
    log = open(fl.HERE / "logs" / "s3_sampler.log", "a")
    if inject:
        df["d_inj"] = inj_d
        bias = df.d50 - df.d_inj
        bias_lsq = df.d_lsq - df.d_inj
        x = df.wave - df.wave.mean()
        sig = np.hypot(prod.e, ee)
        sl = np.polyfit(x, bias, 1, w=1 / sig)[0]
        sl_lsq = np.polyfit(x, bias_lsq, 1, w=1 / sig)[0]
        msg = (
            f"{tag}: posterior median minus injected mean {bias.mean():+.1f} ppm, slope {sl:+.1f} ppm/um "
            f"(pass-bar weights); least squares minus injected mean {bias_lsq.mean():+.1f}, slope {sl_lsq:+.1f}; "
            f"quarters (median) " + " ".join(f"{q.mean():+.1f}" for q in np.array_split(bias.to_numpy(), 4))
        )
    else:
        s = fl.bar_slope(df.wave.to_numpy(), df.d50.to_numpy(), df.e.to_numpy(), de, ee)
        s_lsq = fl.bar_slope(df.wave.to_numpy(), df.d_lsq.to_numpy(), prod.e.to_numpy(), de, ee)
        msg = (
            f"{tag}: posterior median vs Eureka! slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} "
            f"({s['n_sigma']:.2f}), offset {s['offset']:+.1f}, med {s['med_abs']:.3f}, frac2 {s['frac2']:.3f}, "
            f"error ratio ours/published {s['ratio']:.3f}; start lsq slope {s_lsq['slope']:+.1f}; "
            f"median minus production rms {np.sqrt(np.mean((df.d50 - prod.d) ** 2)):.1f} ppm; "
            f"shortest chain/tau {np.nanmin((NSTEPS) / df.tau_max):.0f}"
        )
        if "u1_50" in df:
            msg += (
                f"; u1 median of medians {df.u1_50.median():.3f}, u2 {df.u2_50.median():.3f}, "
                f"channels with u1_50 < 0.02: {int(np.sum(df.u1_50 < 0.02))}, u2_50 < 0.02: "
                f"{int(np.sum(df.u2_50 < 0.02))}"
            )
    print(msg)
    print(msg, file=log)
    log.close()
    df.to_csv(fl.HERE / "logs" / f"sampled_{tag}.csv", index=False)


if __name__ == "__main__":
    main()
