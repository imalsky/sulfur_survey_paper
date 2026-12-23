"""Take every row of each corrected posterior within exp(-14) of the largest weight, for the Hubble test."""

import argparse
import sys
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import hfit, spotcube
import spots as S

W = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/hubble_test"
for key, name in {
    "hatp26b": "hatp26b_full",
    "hatp1b": "hatp1b_full",
    "gj3470b": "gj3470b_full",
    "hd189733b": "hd189733b_wide+hd189733b_more",
    "wasp80b": "wasp80b_full",
}.items():
    run, old = spotcube.load(name, argparse.Namespace(data=None, add=[], soss=False))
    lw = np.log(run.iw) + hfit.conditional(run)[0] - old
    lw = np.where(np.isfinite(lw) & np.isfinite(run.mu).all(1), lw, -np.inf)
    w = np.exp(lw - lw.max())
    w /= w.sum()
    j = np.flatnonzero(lw > lw.max() - 14)
    iw = w[j] / w[j].sum()
    rows = [np.load(S.HERE / "runs" / p / "rows.npz") for p in name.split("+")]
    Y = np.concatenate([r["Y"] for r in rows])[j]
    out = {k: getattr(run, k)[j] for k in ("mu", "h", "th")}
    full = [float(w @ run.th[:, run.names.index(v)]) for v in S.PAR.values()]
    sub = [float(iw @ out["th"][:, run.names.index(v)]) for v in S.PAR.values()]
    sd = [float(np.sqrt(w @ (run.th[:, run.names.index(v)] - f) ** 2)) for v, f in zip(S.PAR.values(), full)]
    np.savez(
        f"{W}/out/{key}_pick.npz",
        idx=j,
        iw=iw,
        Y=Y,
        names=run.names,
        d=run.d,
        sig=run.sig,
        g=run.g,
        ref=run.ref,
        wl=run.obs["wl"],
        **out,
    )
    print(
        key,
        name,
        "ESS all",
        int(1 / (w**2).sum()),
        "rows picked",
        len(j),
        "ESS picked",
        int(1 / (iw**2).sum()),
        "mean of picked less all, sigma",
        np.round((np.array(sub) - full) / sd, 2),
        flush=True,
    )
