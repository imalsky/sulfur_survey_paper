"""Check the linear shift with the full model: solve theta_ref + dtheta (the Fisher shift for a +1 sigma mass) and
compare it with mock data made at the true (heavier) mass.

  lincheck.py jobs FISHER_JSON JOBS_JSON OUT_JSON VARIANT:SET:PRIOR:SIGN [...]   write the job list
  lincheck.py eval FISHER_JSON JOBS_JSON LC_JOBS_JSON FD_OUT LC_OUT OBS_NPZ CONFIG_JSON

A job moves theta by SIGN times the Fisher shift of a +1 sigma mass. The mock data are the exact +-1 sigma
responses at the reference (lnM_rt from rt_000.npz, lnM_all from its +1 sigma job).
For each variant the chi-square against the mock is reported for: the reference (nothing refitted, offsets refitted),
the linear prediction, and the full model at theta_ref + dtheta with the offsets refitted.
"""

import json
import sys
from pathlib import Path

import numpy as np


def write_jobs(fj, jj, outp, *cases):
    """cases: "variant:set:prior:sign" strings."""
    f, spec = json.loads(Path(fj).read_text()), json.loads(Path(jj).read_text())
    th0 = np.asarray(spec["jobs"][0]["theta"])
    jobs = []
    for c in cases:
        mv, sset, prior, sg = c.split(":")
        v = f["sets"][sset]["variants"][mv]
        d = float(sg) * np.array([v[prior]["shift"][n] for n in spec["names"]])
        jobs.append(
            {
                "id": len(jobs),
                "label": f"linstep {mv} {sset} {prior} {sg}",
                "theta": (th0 + d).tolist(),
                "dlnM_all": 0.0,
                "variant": mv,
                "set": sset,
                "prior": prior,
                "sign": float(sg),
            }
        )
    out = dict(spec, jobs=jobs, rt_steps=[])
    Path(outp).write_text(json.dumps(out, indent=1))
    for j in jobs:
        print(j["id"], j["label"])


def evaluate(fj, jj, lj, fd_out, lc_out, obs_p, cfg_p):
    """Chi-square of the reference, the linear prediction and the full model against the mock data."""
    f, spec, lc = (json.loads(Path(p).read_text()) for p in (fj, jj, lj))
    cfgj = json.loads(Path(cfg_p).read_text())
    with np.load(obs_p) as z:
        sigma, group = z["sigma"], z["group"]
    offs = [g for g in cfgj["instrument_groups"] if g != cfgj["offset_reference"]]
    Ow = np.stack([(group == g).astype(float) for g in offs], axis=1) / sigma[:, None]

    def chi2_off(r):  # r: whitened residual; offsets profiled
        c = np.linalg.lstsq(Ow, r, rcond=None)[0]
        return float(np.sum((r - Ow @ c) ** 2))

    mu0 = np.load(Path(fd_out) / "job_000.npz")["mu"]
    sig_m = float(spec["lnM_sigma"])
    rt = np.load(Path(fd_out) / "rt_000.npz")
    mock = {}
    for sg in (1.0, -1.0):
        for k, (p, d) in enumerate(zip(rt["params"], rt["deltas"])):
            if str(p) == "lnM_rt" and np.isclose(d, sg * sig_m):
                mock[("lnM_rt", sg)] = rt["mu"][k]
        for j in spec["jobs"]:
            if j.get("param") == "lnM_all" and np.isclose(j["delta"], sg * sig_m):
                r = np.load(Path(fd_out) / f"job_{j['id']:03d}.npz")
                if bool(r["ok"]):
                    mock[("lnM_all", sg)] = r["mu"]
    res = {}
    for j in lc["jobs"]:
        mv, sg = j["variant"], float(j["sign"])
        r = np.load(Path(lc_out) / f"job_{j['id']:03d}.npz")
        if not np.array_equal(r["theta"], np.asarray(j["theta"])):
            raise SystemExit("stale linear-step file")
        v = f["sets"][j["set"]]["variants"][mv][j["prior"]]
        e = {
            "certified": bool(r["ok"]),
            "acc": int(r["acc"]),
            "chi2_ref_nothing_refit": float(np.sum(((mock[(mv, sg)] - mu0) / sigma) ** 2)),
            "chi2_ref_offsets_refit": chi2_off((mock[(mv, sg)] - mu0) / sigma),
            "chi2_linear_prediction": v["dchi2_all_refit"],
            "chi2_full_model_at_shift_offsets_refit": chi2_off((mock[(mv, sg)] - r["mu"]) / sigma),
        }
        res[f"{mv} {j['set']} {j['prior']} {sg:+.0f}"] = e
        print(
            f"{mv} {sg:+.0f} sigma ({j['set']}, prior {j['prior']}): certified {e['certified']} acc {e['acc']}; "
            f"chi2 vs mock: reference "
            f"{e['chi2_ref_nothing_refit']:.2f} (offsets refit {e['chi2_ref_offsets_refit']:.2f}); linear prediction "
            f"after refit {e['chi2_linear_prediction']:.2f}; full model at the shifted point, offsets refit "
            f"{e['chi2_full_model_at_shift_offsets_refit']:.2f}"
        )
    Path(lc_out, "lincheck.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "jobs":
        write_jobs(*sys.argv[2:])
    else:
        evaluate(*sys.argv[2:9])
