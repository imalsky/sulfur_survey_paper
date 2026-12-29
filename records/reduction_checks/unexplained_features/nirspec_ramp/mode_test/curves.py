"""Error of the depth by wavelength, % of the depth, from each set's own ramp. python curves.py (Eureka! python, from the survey folder).

NIRSpec: B. NIRCam: B as an upper size; the fits scale it by b. WASP-166b (two pairs): the one charge curve of NRS1, fitted to the other three sets.
"""
import contextlib
import io
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modes as M  # noqa: E402

with contextlib.redirect_stdout(io.StringIO()):
    import onecurve as O  # noqa: E402

N = 24  # parts of the detector
P = O.fit([O.data[t][1] for t in O.LONG])
DIR = {"HD209458b_F322W2_nrcalong": "HD209458b_F322W2", "HD209458b_F444W_nrcalong": "HD209458b_F444W"}
for tag in M.FILES:
    if "G395H" in tag or tag.startswith("HAT-P-1b"):
        continue
    q, y, g, a, keep, sh, _ = M.load(tag)
    d = tag.rsplit("_", 1)
    f3 = sorted(Path(f"data/inhouse_reductions/{DIR.get(tag, d[0])}/{d[1]}").glob("Stage3/*/*/S3_*_SpecData.h5"))[-1]
    with h5py.File(f3) as h:
        wave = dict(zip(h["x"][:].astype(int), h["wave_1d"][:], strict=True))
    g = np.array([c for c in g if c in wave and np.isfinite(wave[c])])
    f, n = y[sh < 1e-6].mean(0), y.shape[1]
    wl, err = [], []
    for c in np.array_split(g, N):
        wl.append(np.mean([wave[i] for i in c]))
        if tag.startswith("WASP-166b"):
            r = f[:, c].mean(1)
            err.append([O.predict(P, [(r[0] + np.cumsum(r) - r / 2, r)])[1]])
        else:
            err.append([M.response(f[:, c].sum(1), *k)[2] for k in M.smooths(n)])
    o = np.argsort(wl)
    np.savez(Path(__file__).parent / f"curve_{tag}.npz", wl=np.array(wl)[o], err=np.array(err)[o])
    print(f"{tag:26s} {min(wl):.2f}-{max(wl):.2f} um; mean {np.mean(err, 0).round(2)}; by wavelength " + " ".join(f"{v:+.2f}" for v in np.array(err)[o, 0]))
