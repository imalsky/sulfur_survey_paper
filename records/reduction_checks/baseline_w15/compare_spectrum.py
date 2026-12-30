"""Compare the baseline's fitted spectrum of WASP-15b with the published BOWIE-ALIGN Eureka! spectrum.

usage: compare_spectrum.py RUN_DIR GRID ARM [ARM ...]      (an arm may be DET:ARM to give one detector only)
No offset is removed. Per arm and detector: the mean difference, the median and largest |difference| in units of
the published error, the fraction beyond 1 sigma, and our error over the published error.
"""

import pathlib
import sys

import numpy as np
import pandas as pd

run, grid, arms = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
SPECTRA = (
    pathlib.Path(__file__).resolve().parents[3]
    / "records"
    / "published_spectra"
    / "raw"
    / "zenodo_14779026"
    / "transmission_spectra"
    / "Eureka_r1"
)
TABLE = {
    "R100": "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    "R400": "WASP-15b_Eureka_transmsission_spectrum_R400_17July24.dat",
}
PPM = 1e6
centre, half, depth, err_lo, err_hi = np.loadtxt(SPECTRA / TABLE[grid], unpack=True)
gap = int(np.argmax(np.diff(centre)))  # the detector gap is the largest step between bin centres
published = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}


def ours(det: str, arm: str) -> tuple[np.ndarray, np.ndarray]:
    """Return the fitted depth and its error of every bin, from the newest Stage 5 run of one arm and detector."""
    folder = sorted((run / det / f"Stage5_{arm}_{grid}").glob("S5_*/ap*"), key=lambda p: p.stat().st_mtime)[-1]
    depths, errors = [], []
    for f in sorted(folder.glob("S5_emcee_fitparams_ch*.csv")):
        t = pd.read_csv(f, index_col=0, sep=None, engine="python")
        row = t.loc[[i for i in t.index if str(i).startswith("rp")][0]]
        rp, sigma = float(row["50th"]), 0.5 * (float(row["+1sigma"]) + abs(float(row["-1sigma"])))
        depths.append(rp**2)
        errors.append(2 * rp * sigma)
    return np.array(depths), np.array(errors)


print(f"{'arm':9s} {'det':5s} bins  mean diff ppm   |diff|/err: median   max   beyond 1 sigma   our err / published")
for spec in arms:
    dets, arm = (("nrs1", "nrs2"), spec) if ":" not in spec else ((spec.split(":")[0],), spec.split(":")[1])
    for det in dets:
        d, e = ours(det, arm)
        pd_, pe = depth[published[det]], 0.5 * (err_lo[published[det]] + err_hi[published[det]])
        if d.size != pd_.size:
            raise SystemExit(f"{arm} {det}: {d.size} fitted bins, {pd_.size} published")
        z = (d - pd_) / pe
        print(
            f"{arm:9s} {det:5s} {d.size:4d}  {np.mean(d - pd_) * PPM:13.1f}   "
            f"{np.median(np.abs(z)):18.3f} {np.abs(z).max():5.2f}"
            f"   {np.mean(np.abs(z) > 1):14.2f}   {np.median(e / pe):19.3f}"
        )
        # the survey's pass bar: one constant offset removed, both errors in quadrature
        sigma = np.hypot(e, pe)
        weight = 1 / sigma**2
        offset = np.sum(weight * (d - pd_)) / np.sum(weight)
        resid = np.abs(d - offset - pd_) / sigma
        print(
            f"{'':15s} pass-bar form: offset {offset * PPM:+.1f} ppm, "
            f"median |resid| {np.median(resid):.3f} (limit 0.5),"
            f" beyond 2 sigma {np.mean(resid > 2):.2f} (limit 0.05), error ratio {np.median(e / pe):.3f} (0.7 to 1.4)"
        )
