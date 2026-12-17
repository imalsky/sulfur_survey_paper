"""Sum Stage 3 optimal spectra into the record's 49 bins, optionally without some columns; write a light-curve file.

usage: bin_from_s3.py PILOT_DIR SPECDATA_H5 OUT_H5 [EXCLUDE_LOG]
PILOT_DIR is the pilot work folder (it holds record/, the record's Zenodo files).
EXCLUDE_LOG is a column_depths.py log: every column it lists ("  x <col> ...") is left out of its bin. No clipping
is done (the same for any input, so two outputs compare like for like). The output holds time, data, err, mask,
wave_mid and the record's exotic-ld_quad, which is what lsq_depths.py reads.
"""

import pathlib
import re
import sys

import h5py
import numpy as np

RECORD_LC = pathlib.Path("record/ZENODO/3_SPECTROSCOPIC_LIGHT_CURVES/NIRCam_F322W2/R100/S4_wasp39b_ap0_bg0_LCData.h5")


def main() -> None:
    """Bin and write."""
    if len(sys.argv) not in (4, 5):
        raise SystemExit(__doc__)
    exclude = set()
    if len(sys.argv) == 5:
        exclude = {int(m) for m in re.findall(r"^  x (\d+) ", pathlib.Path(sys.argv[4]).read_text(), re.MULTILINE)}
    with h5py.File(pathlib.Path(sys.argv[1]) / RECORD_LC) as r:
        lo, hi, mid, ld = r["wave_low"][()], r["wave_hi"][()], r["wave_mid"][()], r["exotic-ld_quad"][()]
    with h5py.File(sys.argv[2]) as f:
        flux, err, x, wave, time = (f[k][()] for k in ("optspec", "opterr", "x", "wave_1d", "time"))
    keep = ~np.isin(x, list(exclude))
    data, error = [], []
    for a, b in zip(lo, hi, strict=True):
        cols = (wave >= a) & (wave < b) & keep
        data.append(np.nansum(flux[:, cols].astype(float), axis=1))
        error.append(np.sqrt(np.nansum(err[:, cols].astype(float) ** 2, axis=1)))
    with h5py.File(sys.argv[3], "w") as out:
        out["time"], out["data"], out["err"] = time, np.array(data), np.array(error)
        out["mask"] = np.zeros_like(out["data"][()], dtype=bool)
        out["wave_mid"], out["exotic-ld_quad"] = mid, ld
    sys.stdout.write(f"{sys.argv[3]}: 49 bins, {len(exclude)} columns left out\n")


if __name__ == "__main__":
    main()
