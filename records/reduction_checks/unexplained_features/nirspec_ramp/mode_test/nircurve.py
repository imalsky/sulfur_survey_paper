"""NIRCam: does the early excess line up between visits by time since reset or by charge? python nircurve.py (Eureka! python, from the survey folder)."""
import glob
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modes as M  # noqa: E402

for tag in [t for t in M.FILES if "nrcalong" in t]:
    v, f = tag.split("_")[:2]
    hit = [h for pat in (f"data/inhouse_reductions/{v}*{f}*/**/*rateints.fits", f"data/inhouse_reductions/{v[:2]}*{v[-5:]}*{f}*/**/*rateints.fits", f"data/inhouse_reductions/**/{v}*/**/*uncal.fits") for h in glob.glob(pat, recursive=True)]
    head = ""
    for h in hit[:200]:
        k = fits.getheader(h)
        if k.get("PUPIL") == "GRISMR" and k.get("FILTER") == f:
            head = {x: k.get(x) for x in ("READPATT", "SUBARRAY", "NGROUPS", "TFRAME", "TGROUP", "NOUTPUTS", "NFRAMES", "GROUPGAP")}
            break
    q, y, g, a, keep, sh, _ = M.load(tag)
    z = y[sh < 1e-6].mean(0)
    light = z.sum(0)[g]
    print(tag, head)
    for lab, c in (("faint", g[np.argsort(light)[: len(g) // 3]]), ("bright", g[np.argsort(light)[-(len(g) // 3) :]])):
        r = z[:, c].mean(1)
        x = r[0] + np.cumsum(r) - r / 2
        ref = r[-max(len(r) // 3, 1) :].mean()
        print(f"   {lab:7s} rate {ref:6.0f} DN a pair (sum over trace); charge, thousand DN: " + " ".join(f"{i / 1e3:.1f}" for i in x[:6]) + "; excess %: " + " ".join(f"{i / ref * 100 - 100:+.2f}" for i in r[:6]) + "; excess DN: " + " ".join(f"{i - ref:+.1f}" for i in r[:6]))
