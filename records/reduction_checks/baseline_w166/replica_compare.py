"""Compare the WASP-166b replicas (the published control files run here) with the published constant-width table.

usage: replica_compare.py RUN_ROOT      (RUN_ROOT holds ourS1/ and mast/, each with Stage5_<arm>_lsq)
Each replica is the published Stage 2-5 recipe of Mayo et al. 2025 with a least-squares fit, started from the
survey's Stage 1 (ourS1) or from the archive's rate files (mast), with Eureka! as released (shipped) or with its two
Stage 3 defects repaired (both). Differences are replica minus published, in the published errors. The six channels
fitted with the published nested sampling show what the least-squares fit itself changes.
"""

import pathlib
import sys

import numpy as np
from astropy.table import Table

root = pathlib.Path(sys.argv[1])
RECORD = (
    pathlib.Path(__file__).resolve().parents[3]
    / "records"
    / "published_spectra"
    / "raw"
    / "zenodo_14503925"
    / "unpacked"
    / "Zenodo_WASP-166b_(202504xx)"
    / "2._Data_Reduction"
    / "2.2._NIRSpec"
    / "2.2.3._Constant_width_(0.01797_mic)_bins"
    / "2.2.3.2._Eureka_output"
)
PPM = 1e6
OUTLIER_BIN = 3.474  # um: centre of the bin that was 5.8 sigma high in the survey's first reduction


def depths(folder: pathlib.Path, sampler: str) -> np.ndarray:
    """Return the depth rp**2 of every channel from the Stage 5 fit-parameter files of one sampler."""
    (run,) = [p for p in folder.glob("S5_*/ap*") if p.is_dir()]
    files = sorted(run.glob(f"S5_{sampler}_fitparams_ch*.csv"))
    column = "50th" if sampler == "dynesty" else "Mean"
    out = []
    for f in files:
        table = Table.read(f, format="csv")
        out.append(float(table[column][list(table["Parameter"]).index("rp")]) ** 2)
    return np.array(out)


(table_file,) = RECORD.glob("S6_*Table_Save*.txt")
published = Table.read(table_file, format="ascii.ecsv")
wl, pub = np.array(published["wavelength"]), np.array(published["rp^2_value"])
err = 0.5 * (np.array(published["rp^2_errorneg"]) + np.array(published["rp^2_errorpos"]))
weight = 1 / err**2
bin_index = int(np.argmin(np.abs(wl - OUTLIER_BIN)))
print(
    f"published: {wl.size} bins, {wl.min():.3f}-{wl.max():.3f} um, median error {np.median(err) * PPM:.0f} ppm; "
    f"bin at {wl[bin_index]:.4f} um reads {pub[bin_index] * PPM:.0f} +- {err[bin_index] * PPM:.0f} ppm"
)
print(
    "replica         offset (ppm)   rms after offset (ppm)   median |resid| (sigma)   beyond 2 sigma   "
    f"bin at {wl[bin_index]:.3f} um (ppm)"
)
for start in ("ourS1", "mast"):
    for arm in ("shipped", "both"):
        folder = root / start / f"Stage5_{arm}_lsq"
        if not folder.exists():
            continue
        ours = depths(folder, "lsq")
        if ours.size != pub.size:
            raise SystemExit(f"{folder}: {ours.size} channels, the published table has {pub.size}")
        diff = ours - pub
        offset = np.sum(weight * diff) / weight.sum()
        resid = (diff - offset) / err
        print(
            f"{start:6s} {arm:8s} {offset * PPM:+8.1f}       {np.std(diff - offset) * PPM:8.1f}                 "
            f"{np.median(np.abs(resid)):.2f}                    {int((np.abs(resid) > 2).sum()):3d}             "
            f"{ours[bin_index] * PPM:.0f}"
        )
nested = root / "mast" / "Stage5_shipped"
if nested.exists():
    sampled = depths(nested, "dynesty")
    fitted = depths(root / "mast" / "Stage5_shipped_lsq", "lsq")[: sampled.size]
    change = (fitted - sampled) * PPM
    print(
        f"\nleast squares minus nested sampling, first {sampled.size} channels of mast/shipped (ppm): "
        + " ".join(f"{c:+.1f}" for c in change)
        + f"; published minus nested sampling: "
        + " ".join(f"{c:+.1f}" for c in (pub[: sampled.size] - sampled) * PPM)
    )
