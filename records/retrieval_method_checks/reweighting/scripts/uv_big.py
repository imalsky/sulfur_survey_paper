"""uv_shift.py for a large row set solved in chunks: python uv_big.py NAME_big [NAME_big ...]

The rows' own spectra (nas/spectra_nas.py) stand for the run's UV, so only the changed files are solved:
runs/_uv/<NAME>/<variant>_c<i>.npz. A row that does not certify under the changed file counts as lost.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from spots import Run, shifts

UV = Path(__file__).resolve().parent / "runs"

for name in sys.argv[1:]:
    run, res = Run(name), {}
    mu, h, iw, th = run.mu, run.h, run.iw, run.th
    one = np.ones(len(run.d))
    base = run.fixed(one)
    files = sorted((UV / "_uv" / name).glob("*_c*.npz"))
    print(f"\n{name}: rows {len(iw)}, ESS {1 / (iw**2).sum():.0f}")
    for v in sorted({f.stem.rsplit("_c", 1)[0] for f in files}):
        parts = [np.load(f) for f in files if f.stem.rsplit("_c", 1)[0] == v]
        pick, ok, m = (np.concatenate([p[k] for p in parts]) for k in ("pick", "ok", "mu"))
        ok &= np.isfinite(m).all(1)
        lost = float(iw[pick][np.logical_not(ok)].sum() / iw[pick].sum())
        i = pick[ok]
        run.mu, run.h, run.iw, run.th = m[ok], h[i], iw[i] / iw[i].sum(), th[i]
        out = res[v] = shifts(run, run.fixed(one) - base[i], np.random.default_rng(0)) | {"lost": lost, "chunks": len(parts)}
        print(f"  {v:16s} chunks {len(parts)}  ln B {out['lnB']:+6.2f}  ESS {out['ess']:4.0f}/{out['ess0']:.0f}  lost {lost:.3f}  "
              + "  ".join(f"{k} {out[k][0]:+.2f}+-{out[k][1]:.2f} (x{out[k][2]:.2f})" for k in ("O/H", "C/O", "S/O", "Kzz", "Tirr")))
    (UV / name / "uv_shift.json").write_text(json.dumps(res, indent=1))
