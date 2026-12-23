"""Correct a finished run by reweighting its rows: exact gas mixing and the final spectra (notes: "What the corrected code
and spectra do to the runs"). Writes a run folder like the original's that figures.py reads; the original is only read.

    python correct.py NAME[+NAME] RUN_COPY OUT_DIR SPEC.yaml      from the vulcan-retrieval root

runs/<NAME> holds the drawn rows (pick_rows.py) and the final spectra (observations.npz, by final_obs.py), exact/out/<NAME>.npz
the rows' depths and d depth / d lnR0 on those bins. RUN_COPY is a copy of the run's output folder; SPEC.yaml names the final
spectra. At fixed chemistry, T-P and cloud the new likelihood is integrated over lnR0 and the offsets, as spots.py does.

A row was drawn at its own lnR0 = x with likelihood L(x). For any density h(x) of unit integral, h(x) / L(x) estimates
1 / integral L dx without bias; h here is close to the row's conditional density of lnR0 (hfit.py), so the estimate has little
scatter. The largest weights are Pareto-smoothed (Vehtari et al. 2024).

The rule for keeping a corrected run: MIN_ESS effective rows, MIN_KEPT of what the same rows had before, a Pareto shape of the
largest weights of at most MAX_K, and no shift above MAX_SHIFT sigma. Rows cannot show a region the run never sampled.
"""
import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import spotcube
import spots as S
import yaml
from hfit import conditional
from scipy.special import logsumexp
from scipy.stats import genpareto

MIN_ESS, MIN_KEPT, MAX_K, MAX_SHIFT = 500, 0.2, 0.7, 1.0
RULED = ("O/H", "C/O", "S/O", "Kzz")  # the quantities the shift rule reads
PPM = 1e-6  # the run files hold offsets in ppm
AT_BOUND = 1e-3  # largest weight within 4 sigma of an offset's or lnR0's prior bound; beyond it the integrals here do not hold
FIXES = [
    "gases combined exactly (vulcan-forward 0.42.0)",
    "final spectra of the spec",
    "not in these numbers: the finer photolysis grid (2 nm bins from 360 nm, not 240), at most 0.1 sigma",
    "not in these numbers: UV cross sections at the layers' temperature (vulcan-retrieval notes, Physics assumptions and limitations)",
]
KEPT_FILES = ("vulcan_cfg.yaml", "target_manifest.json", "target_digest.txt", "spec.yaml")  # the run's identity, not its results


def smooth(lw):
    """Return Pareto-smoothed normalised ln weights and the generalised Pareto shape of the largest."""
    r = np.exp(lw - lw.max())
    m = int(min(0.2 * len(r), 3 * np.sqrt(len(r))))
    o = np.argsort(r)
    tail, cut = o[-m:], r[o[-m - 1]]
    k, _, scale = genpareto.fit(r[tail] - cut, floc=0)
    r[tail] = np.minimum(cut + genpareto.ppf((np.arange(m) + 0.5) / m, k, scale=scale), 1.0)
    with np.errstate(divide="ignore"):
        lw = np.log(r)
    return lw - logsumexp(lw), float(k)


def check_bins(name, o):
    """Refuse exact spectra that were computed on other bins than the final spectra's."""
    for p in name.split("+"):
        files = sorted((S.HERE / "exact/obs" / p).glob("*.csv"))
        edges = np.concatenate([np.loadtxt(f, delimiter=",", skiprows=1, usecols=(2, 3)) for f in files])
        want = np.column_stack([o["wl_lo"], o["wl_hi"]])
        if len(edges) != len(want) or np.abs(np.sort(edges, axis=0) - np.sort(want, axis=0)).max() > 1e-7:
            raise ValueError(f"exact/out/{p}.npz was computed on {len(edges)} bins that are not the {len(want)} final ones: run exact_spectra.py again")


def final_observations(spec):
    """Return the observations the spec names."""
    from retrieval_framework import observations
    from retrieval_framework.run_setup import load_spec

    return observations.load_real_observations(load_spec(str(spec)).cfg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("copy", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("spec", type=Path)
    args = ap.parse_args()
    run, old = spotcube.load(args.name, argparse.Namespace(data=None, add=[], soss=False))
    want = final_observations(args.spec)
    used = np.isfinite(run.sig)  # a bin the spec leaves out has an infinite error (final_obs.py)
    for k in ("wl_lo", "wl_hi", "depth", "sigma"):
        if len(want[k]) != used.sum() or not np.allclose(want[k], run.obs[k][used], rtol=1e-9, atol=0):
            raise ValueError(f"runs/{args.name.split('+')[0]}/observations.npz: {k} is not that of {args.spec}: run final_obs.py")
    if list(np.asarray(want["group"]).astype(str)) != list(run.g[used]):
        raise ValueError("the groups of the final spectra are in another order")
    check_bins(args.name, run.obs)
    rows = [np.load(S.HERE / "runs" / p / "rows.npz") for p in args.name.split("+")]
    row = {k: np.concatenate([r[k] for r in rows]) for k in ("theta", "u", "row", "Y", "refs")}
    post = np.load(args.copy / "nautilus_posterior.npz")
    if not np.array_equal(row["theta"], post["theta"][row["row"]]):
        raise ValueError("the rows are not those of RUN_COPY's posterior")
    # ---- weights
    log_l, dx, sd, terms = conditional(run)
    raw = np.log(run.iw) + log_l - old
    keep = np.isfinite(raw)
    lost = 1 - run.iw[keep].sum()
    lw, khat = smooth(raw[keep])
    w = np.zeros(len(raw))
    w[keep] = np.exp(lw)
    # ---- lnR0 and the offsets, drawn from their conditional distributions
    rng = np.random.default_rng(3)
    step = dx + sd * rng.normal(size=len(dx))
    off, near = [], 0.0
    for *_, t in terms:
        if t is not None:
            a, b, big_w = t
            s = np.sqrt(1 / big_w + (b * sd) ** 2)
            near = max(near, w[np.abs(a - dx * b) + 4 * s > S.OFF].sum())
            off.append((a - step * b + rng.normal(size=len(dx)) / np.sqrt(big_w)) / PPM)
    th, u, j = row["theta"].copy(), row["u"].copy(), run.names.index("lnR0")
    lo, hi = float(post["prior_lo"][j]), float(post["prior_hi"][j])
    x = th[:, j] + dx
    near = max(near, w[(x - 4 * sd < lo) | (x + 4 * sd > hi)].sum())
    if near > AT_BOUND:
        raise ValueError(f"{near:.3f} of the weight has an offset or lnR0 within 4 sigma of its prior bound: the integrals do not hold there")
    th[:, j] += step
    f = np.clip((th[:, j] - lo) / (hi - lo), 1e-12, 1 - 1e-12)
    u[:, j] = np.log(f / (1 - f))
    # ---- the rule
    ess0, ess = 1 / (run.iw**2).sum(), 1 / (w**2).sum()
    shift = {}
    for lab, k in S.PAR.items():
        v = run.th[:, run.names.index(k)]
        a, b = run.iw @ v, w @ v
        s = np.sqrt(run.iw @ (v - a) ** 2)
        shift[lab] = [float((b - a) / s), float(np.sqrt(w @ (v - b) ** 2) / s)]
    largest = max(abs(shift[q][0]) for q in RULED)
    ok = {
        f"effective rows {ess:.0f} at least {MIN_ESS}": ess >= MIN_ESS,
        f"share kept {ess / ess0:.2f} at least {MIN_KEPT}": ess >= MIN_KEPT * ess0,
        f"Pareto shape {khat:.2f} at most {MAX_K}": khat <= MAX_K,
        f"largest shift {largest:.2f} at most {MAX_SHIFT} sigma": largest <= MAX_SHIFT,
    }
    i = int(np.argmax(np.where(keep, log_l, -np.inf)))
    rr, rt, _ = (sum(t[k][i] for t in terms) for k in range(3))
    chi2 = float(rr - rt * dx[i])
    print(f"{args.name}: {len(w)} rows, effective {ess0:.0f} before, {ess:.0f} after; {'KEEP' if all(ok.values()) else 'RERUN'}")
    for k, v in ok.items():
        print(f"   {'pass' if v else 'FAIL'}  {k}")
    print("   shift (sigma) and width ratio: " + "  ".join(f"{k} {v[0]:+.2f} (x{v[1]:.2f})" for k, v in shift.items()))
    print(f"   best row's chi-square {chi2:.1f} for {used.sum()} bins; weight with no finite spectrum {lost:.1e}")
    # ---- the corrected run folder
    args.out.mkdir(parents=True, exist_ok=True)
    static = {k: post[k] for k in ("param_names", "prior_type", "prior_lo", "prior_hi", "nuisance_names")}
    q = np.flatnonzero(keep)
    np.savez(
        args.out / "nautilus_posterior.npz", theta=th[q], u=u[q], log_w=lw, nuisance=np.array(off).T.reshape(len(th), -1)[q], row=row["row"][q], **static
    )
    (args.out / "anchors").mkdir(exist_ok=True)
    k = run.names.index("Tint") + 1  # the chemistry and T-P block, the anchors' key
    draws = np.unique(np.random.default_rng(7).choice(len(q), size=100, p=np.exp(lw)))  # figures.py's own draws
    np.savez(args.out / "anchors" / "anchors_00000.npz", z=1 / (1 + np.exp(-u[q][draws, :k])), Y=row["Y"][q][draws], refs=row["refs"][q][draws])
    np.savez(args.out / "observations.npz", **{k: v[used] if np.ndim(v) else v for k, v in run.obs.items()})
    for name in KEPT_FILES:
        shutil.copy(args.copy / name, args.out / name)
    cfg = json.loads((args.copy / "config.json").read_text())
    cfg |= {key: yaml.safe_load(args.spec.read_text())["config"][key] for key in ("obs_products", "combo")}
    # the run's own chemistry file: the case's may have changed since
    cfg |= {"out_dir": str(args.out.resolve()), "n_obs_bins": int(used.sum()), "vulcan_cfg_name": str(args.out / "vulcan_cfg.yaml")}
    (args.out / "config.json").write_text(json.dumps(cfg, indent=1))
    from retrieval_framework.nautilus_report import derived_quantities

    note = {
        "fixes": FIXES,
        "rows": len(w),
        "ess_before": ess0,
        "ess_after": ess,
        "pareto_k": khat,
        "shift_and_width": shift,
        "keep": bool(all(ok.values())),
        "chi2_best": chi2,
        "bins": int(used.sum()),
        "weight_lost": float(lost),
        "derived": derived_quantities(args.out),
    }
    (args.out / "correction.json").write_text(json.dumps(note, indent=1))


if __name__ == "__main__":
    main()
