"""Shift of each MIRI run's posterior when the sky-background bias is taken out of its MIRI depths.

    python sky_shift.py LOG NAME [NAME ...]      writes runs/<NAME>/sky_shift.json and prints a table

LOG is five3.py's table: the bias of the optimal extraction per 0.25 um bin (negative: the depth is too low). It is read
at each bin's centre and subtracted, whole and at half size. With grid.npz the power-law cloud is free (cloud_spots.py);
without it the cloud is the row's own. The Mie cloud, chemistry and T-P are the row's own. Where too few rows survive,
the linear estimate stands: cov(parameter, ln L change) over the parameter's sigma.
"""
import json
import re
import sys

import numpy as np

import cloud_spots as C
import spots as S

LABEL = {"wasp39b": "WASP-39b", "hatp12b": "HAT-P-12b", "wasp107b": "WASP-107b", "wasp80b": "WASP-80b", "hd209458b": "HD209458b"}


def read_bias(path, planet):
    """Bin centres (um) and the optimal extraction's bias (depth) of one planet."""
    block = open(path).read().split(f"== {planet} ")[1].split("== ")[0]
    rows = re.findall(r"(?m)^([\d.]+)-([\d.]+) depth.*optimal +([+-]?\d+)\+-", block)
    a, b, v = np.array(rows, float).T
    return 0.5 * (a + b), v * 1e-6


def main():
    for name in sys.argv[2:]:
        key = name.split("_")[0]
        wl, bias = read_bias(sys.argv[1], LABEL[key])
        free = (S.HERE / "runs" / name / "grid.npz").exists()
        run = C.CloudRun(name) if free else S.Run(name)
        run.iw = run.iw / run.iw.sum()
        one, d0 = np.ones(len(run.d)), run.d.copy()
        log_l = (lambda: run.integral(run.at_eps(one), C.TOP)) if free else (lambda: run.fixed(one))
        q = run.g == "MIRI"
        at = np.interp(run.obs["wl"][q], wl, bias)
        base, res = log_l(), {}
        print(f"\n{name}: cloud {'free' if free else 'fixed'}, MIRI bins {q.sum()}, median error {np.median(run.sig[q]) * 1e6:.0f} ppm, "
              f"bias {at.min() * 1e6:.0f} to {at.max() * 1e6:.0f} ppm, about its mean in errors {np.sqrt((((at - at.mean()) / run.sig[q]) ** 2).sum()):.1f}")
        for lab, a in (("half", 0.5), ("whole", 1.0)):
            run.d = d0.copy()
            run.d[q] -= a * at
            dl = log_l() - base
            res[lab] = S.shifts(run, dl, np.random.default_rng(0))
            m = run.iw @ dl
            lin = {}
            for k, p in S.PAR.items():
                x = run.th[:, run.names.index(p)]
                c = x - run.iw @ x
                lin[k] = float(run.iw @ (c * (dl - m)) / np.sqrt(run.iw @ c**2))
            res[lab] |= {"linear": lin, "best": float((base + dl).max() - base.max())}
            v = res[lab]
            print(f"  {lab:6s} best ln L {v['best']:+.1f}  mean {v['lnB']:+.2f}  ESS {v['ess']:.0f}/{v['ess0']:.0f}  "
                  + "  ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (lin {lin[k]:+.2f}, x{v[k][2]:.2f})" for k in S.PAR))
        run.d = d0
        (S.HERE / "runs" / name / "sky_shift.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
