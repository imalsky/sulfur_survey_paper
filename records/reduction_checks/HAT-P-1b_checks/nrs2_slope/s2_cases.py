"""Step 2: least-squares cases on the 65 NRS2 published-grid light curves, one stated choice at a time and together.

usage: s2_cases.py NPROC   (writes logs/case_<name>.csv, logs/white_joint.log, logs/s2_cases.log)

Each case refits every channel with the production errors held (depth errors for the slope are the production
emcee errors, so only the depths move). The orbit cases include our own joint NRS1+NRS2 white-light least-squares
fit (shared t0, a/R*, i; per detector rp, c0, c1; Eureka!'s white light curves from our Stage 5 white tables), with
the white coefficients fixed at our model and free (Table A1 of the paper quotes errors on the white u1 and u2).
"""

import glob
import multiprocessing
import sys

import batman
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

LOG = open(fl.HERE / "logs" / "s2_cases.log", "w")


def say(*a):
    print(*a, flush=True)
    print(*a, file=LOG, flush=True)


def white_table(det):
    f = glob.glob(f"{fl.TOP}/{det}/Stage5_white/*/*/S5_hatp1b_{det}_ap4_bg8_Table_Save_white.txt")[0]
    t = Table.read(f, format="ascii.ecsv")
    return np.asarray(t["time"]) + 60632.0, np.asarray(t["lcdata"]), np.asarray(t["lcerr"])


def joint_white(u_white, free_u):
    """Joint white-light least squares over NRS1 and NRS2. u_white: {det: (u1, u2)} start or fixed values."""
    data = {d: white_table(d) for d in ("nrs1", "nrs2")}
    models = {}
    for d, (t, f, e) in data.items():
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w = fl.OURS_NRS2["t0"], fl.PER_OURS, 9.98, 85.73, 0.0, 90.0
        p.rp, p.limb_dark, p.u = 0.118, "quadratic", list(u_white[d])
        models[d] = (p, batman.TransitModel(p, t), t - t.mean())
    names = ["t0", "a", "inc"] + [f"{k}_{d}" for d in ("nrs1", "nrs2") for k in ("rp", "c0", "c1")]
    if free_u:
        names += [f"{k}_{d}" for d in ("nrs1", "nrs2") for k in ("u1", "u2")]
    x0 = {"t0": fl.OURS_NRS2["t0"], "a": 9.98, "inc": 85.73}
    lo, hi = {"t0": x0["t0"] - 0.05, "a": 6, "inc": 80}, {"t0": x0["t0"] + 0.05, "a": 14, "inc": 90}
    for d in ("nrs1", "nrs2"):
        x0.update(
            {f"rp_{d}": 0.118, f"c0_{d}": 1.0046, f"c1_{d}": 0.0, f"u1_{d}": u_white[d][0], f"u2_{d}": u_white[d][1]}
        )
        lo.update({f"rp_{d}": 0.05, f"c0_{d}": 0.9, f"c1_{d}": -1, f"u1_{d}": 0, f"u2_{d}": 0})
        hi.update({f"rp_{d}": 0.2, f"c0_{d}": 1.1, f"c1_{d}": 1, f"u1_{d}": 1, f"u2_{d}": 1})

    def resid(x):
        v = dict(zip(names, x))
        out = []
        for d, (t, f, e) in data.items():
            p, m, tl = models[d]
            p.t0, p.a, p.inc, p.rp = v["t0"], v["a"], v["inc"], v[f"rp_{d}"]
            if free_u:
                p.u = [v[f"u1_{d}"], v[f"u2_{d}"]]
            r = (f - m.light_curve(p) * (v[f"c0_{d}"] + v[f"c1_{d}"] * tl)) / e
            out.append(r)
        return np.concatenate(out)

    # Each detector's errors scaled to its own reduced chi-square first (Eureka!'s per-detector noise inflation)
    r0 = least_squares(
        resid,
        [x0[k] for k in names],
        bounds=([lo[k] for k in names], [hi[k] for k in names]),
        x_scale="jac",
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    n1 = len(data["nrs1"][0])
    s1, s2 = np.sqrt(np.mean(r0.fun[:n1] ** 2)), np.sqrt(np.mean(r0.fun[n1:] ** 2))
    data = {
        "nrs1": (data["nrs1"][0], data["nrs1"][1], data["nrs1"][2] * s1),
        "nrs2": (data["nrs2"][0], data["nrs2"][1], data["nrs2"][2] * s2),
    }
    r = least_squares(
        resid,
        r0.x,
        bounds=([lo[k] for k in names], [hi[k] for k in names]),
        x_scale="jac",
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    v = dict(zip(names, r.x))
    cov = np.linalg.inv(r.jac.T @ r.jac)
    err = dict(zip(names, np.sqrt(np.diag(cov))))
    return v, err, (s1, s2)


def run_case(args):
    ch, u, orbit, free_u, quad, u0 = args
    lc = LC
    v = fl.Fitter(lc, ch, u, orbit=orbit, quad=quad).fit(free_u=free_u, u0=u0)
    return ch, v


def case(name, pool, u, orbit, free_u=False, quad=False, u0=None):
    jobs = [(ch, u[ch], orbit, free_u, quad, None if u0 is None else u0[ch]) for ch in range(len(PROD))]
    res = dict(pool.map(run_case, jobs, chunksize=1))
    rows = []
    for ch in range(len(PROD)):
        v = res[ch]
        rows.append(
            {
                "ch": ch,
                "wave": PROD.wave[ch],
                "rp": v["rp"],
                "d": v["rp"] ** 2 * 1e6,
                "rp_err": v["rp_err"],
                "chi2": v["chi2"],
                "n": v["n"],
                "k": v["k"],
                "u1": v.get("u1", u[ch][0]),
                "u2": v.get("u2", u[ch][1]),
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(fl.HERE / "logs" / f"case_{name}.csv", index=False)
    s = fl.bar_slope(PROD.wave.to_numpy(), df.d.to_numpy(), PROD.e.to_numpy(), DE, EE)
    extra = ""
    if free_u:
        at = int(np.sum((df.u1 < 1e-4) | (df.u1 > 1 - 1e-4))), int(np.sum((df.u2 < 1e-4) | (df.u2 > 1 - 1e-4)))
        extra = f"; u1 at a bound in {at[0]}, u2 in {at[1]} of {len(df)}"
        # depth error ratio if their depth errors were free-LD least-squares errors scaled like ours
        ratio = np.median((2 * df.rp * df.rp_err * 1e6) / (2 * BASE.rp * BASE_ERR * 1e6))
        extra += f"; free/fixed depth-error ratio {ratio:.2f}"
    say(
        f"{name:28s} slope {s['slope']:+6.1f} +- {s['slope_err_scaled']:4.1f} ({s['n_sigma']:.2f}), "
        f"offset {s['offset']:+6.1f}, med {s['med_abs']:.3f}{extra}"
    )
    return df, s


def init(lc, prod, de, ee, base, base_err):
    global LC, PROD, DE, EE, BASE, BASE_ERR
    LC, PROD, DE, EE, BASE, BASE_ERR = lc, prod, de, ee, base, base_err


def main():
    nproc = int(sys.argv[1])
    lc = fl.load()
    prod = fl.production()
    _, de, ee = fl.reference("NRS2", "EurTD")
    ld = pd.read_csv(fl.HERE / "logs" / "ld_coeffs.csv")
    u_ours = lc["ld_quad"]
    u_mps2 = ld[["mps2_node_u1", "mps2_node_u2"]].to_numpy()
    u_stag = ld[["stagger_node_u1", "stagger_node_u2"]].to_numpy()
    u_02 = np.full_like(u_ours, 0.2)

    # Joint white-light orbits
    lc1 = fl.load("nrs1")
    uw = {"nrs1": tuple(lc1["ld_quad_white"][0]), "nrs2": tuple(lc["ld_quad_white"][0])}
    jw = {}
    for free_u in (False, True):
        v, err, sc = joint_white(uw, free_u)
        tag = "joint_ldfree" if free_u else "joint_ldfixed"
        jw[tag] = {"t0": v["t0"], "per": fl.PER_OURS, "a": v["a"], "inc": v["inc"], "ecc": 0.0, "w": 90.0}
        msg = (
            f"white {tag}: t0 {v['t0']:.6f} +- {err['t0']:.6f} BMJD, a/R* {v['a']:.4f} +- {err['a']:.4f}, "
            f"i {v['inc']:.4f} +- {err['inc']:.4f}, rp1 {v['rp_nrs1']:.6f}, rp2 {v['rp_nrs2']:.6f}, "
            f"noise scale {sc[0]:.3f} {sc[1]:.3f}"
        )
        if free_u:
            msg += (
                f", u NRS1 {v['u1_nrs1']:.3f} {v['u2_nrs1']:.3f} (+- {err['u1_nrs1']:.3f} {err['u2_nrs1']:.3f}), "
                f"NRS2 {v['u1_nrs2']:.3f} {v['u2_nrs2']:.3f} (+- {err['u1_nrs2']:.3f} {err['u2_nrs2']:.3f})"
            )
        say(msg)
    say(
        f"white Table A1 (Eureka!): a/R* 9.975 +- 0.019, i 85.728 +- 0.015, u NRS1 0.130 0.063, NRS2 0.143 0.073; "
        f"ours alone NRS2: a/R* {fl.OURS_NRS2['a']:.4f}, i {fl.OURS_NRS2['inc']:.4f}"
    )

    base = pd.read_csv(fl.HERE / "logs" / "case_base.csv")
    # least-squares rp errors of the base fit (for the free-LD error ratio)
    base_err = np.array([fl.Fitter(lc, ch, u_ours[ch]).fit()["rp_err"] for ch in range(len(prod))])
    with multiprocessing.Pool(nproc, initializer=init, initargs=(lc, prod, de, ee, base, base_err)) as pool:
        init(lc, prod, de, ee, base, base_err)
        out = {}
        out["base"] = case("base", pool, u_ours, fl.OURS_NRS2)
        out["ld_mps2"] = case("ld_mps2_fixed", pool, u_mps2, fl.OURS_NRS2)
        out["ld_stagger"] = case("ld_stagger_fixed", pool, u_stag, fl.OURS_NRS2)
        out["orbit_A1"] = case("orbit_tableA1", pool, u_ours, fl.TABLE_A1)
        out["orbit_jfix"] = case("orbit_joint_ldfixed", pool, u_ours, jw["joint_ldfixed"])
        out["orbit_jfree"] = case("orbit_joint_ldfree", pool, u_ours, jw["joint_ldfree"])
        out["quad"] = case("baseline_quadratic", pool, u_ours, fl.OURS_NRS2, quad=True)
        out["ld_free"] = case("ld_free_lsq", pool, u_ours, fl.OURS_NRS2, free_u=True)
        out["ld_free_02"] = case("ld_free_lsq_start02", pool, u_ours, fl.OURS_NRS2, free_u=True, u0=u_02)
        out["A1_mps2"] = case("tableA1_mps2_fixed", pool, u_mps2, fl.TABLE_A1)
        out["A1_free"] = case("tableA1_ld_free_lsq", pool, u_ours, fl.TABLE_A1, free_u=True, u0=u_02)

    # Which coefficients do our data prefer? chi-square normalised by each channel's base reduced chi-square
    b = out["base"][0]
    norm = b.chi2 / (b.n - b.k)
    for key in ("ld_mps2", "ld_stagger", "ld_free"):
        dfk = out[key][0]
        dchi = (dfk.chi2 - b.chi2) / norm
        say(
            f"chi2 (normalised) {key} minus ours: {dchi.sum():+.1f} summed; channels preferring ours "
            f"{int(np.sum(dchi > 0))} of {len(dchi)}; extra parameters {int((dfk.k - b.k).sum())}"
        )
    q = out["quad"][0]
    dbic = ((q.chi2 - b.chi2) / norm + np.log(b.n)).to_numpy()
    say(f"quadratic baseline: delta BIC summed {dbic.sum():+.1f}, channels with delta BIC < 0: {int(np.sum(dbic < 0))}")
    LOG.close()


if __name__ == "__main__":
    main()
