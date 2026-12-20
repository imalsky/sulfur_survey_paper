"""Step 5: sensitivity of the slope to a harder time-series clip (the paper's Stage 4 sigma and box width were
optimized; their values appear only in its Fig. A1). Each channel: base fit, points beyond N sigma of the fitted
model (residual scatter) removed, refit; repeated to convergence.

usage: s5_clip.py   (writes logs/s5_clip.log)
"""

import sys

import numpy as np

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

lc = fl.load()
prod = fl.production()
_, de, ee = fl.reference("NRS2", "EurTD")
log = open(fl.HERE / "logs" / "s5_clip.log", "w")
for nsig in (3.0, 4.0):
    d, nclip = [], 0
    for ch in range(len(prod)):
        keep = np.ones(len(lc["t"]), bool)
        for _ in range(10):
            ft = fl.Fitter(lc, ch, lc["ld_quad"][ch], clip=keep)
            v = ft.fit()
            full = fl.Fitter(lc, ch, lc["ld_quad"][ch])
            r = full.f - full.model(v)
            bad = np.abs(r) > nsig * np.std(r[np.isin(full.t, ft.t)])
            newkeep = keep.copy()
            idx = np.flatnonzero(np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch]))
            newkeep[idx[bad]] = False
            if np.array_equal(newkeep, keep):
                break
            keep = newkeep
        nclip += int(np.sum(np.logical_not(keep)))
        d.append(v["rp"] ** 2 * 1e6)
    s = fl.bar_slope(prod.wave.to_numpy(), np.array(d), prod.e.to_numpy(), de, ee)
    msg = (
        f"clip {nsig} sigma: {nclip} points removed over 65 channels; slope {s['slope']:+.1f} +- "
        f"{s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})"
    )
    print(msg)
    print(msg, file=log)
log.close()
