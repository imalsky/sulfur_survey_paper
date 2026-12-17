"""Compare two Stage 3 runs of WASP-39b MIRI that differ only in the gain: errors and optimal-extraction weights.

usage: gain_weights.py FLUXDATA_A.h5 FLUXDATA_B.h5

For each run: the read-noise share of the extraction variance in the aperture (Eureka!'s variance is
|profile x spectrum + background| + v0, all in electrons, so v0 grows as gain^2 and the photon terms as gain).
Between the runs: the ratio of the spectra (the gain ratio), the change of the fractional error opterr/optspec,
and the change of the normalised Horne weights profile/variance in the aperture (median and largest over pixels,
and the 5-10 um and 10-12 um rows apart), and the rms difference of the normalised spectra in time.
"""

import sys

import h5py
import numpy as np

SRC, HW = 25, 5  # trace row of the window and the record's spec_hw
AP = slice(SRC - HW, SRC + HW + 1)
RED_UM = 10.0


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def load(path: str) -> dict[str, np.ndarray]:
    """Return the arrays of one FluxData file needed here (aperture rows only)."""
    with h5py.File(path) as h:
        out = {k: h[k][()] for k in ("optspec", "opterr", "wave_1d", "medflux")}
        for k in ("v0", "bg"):
            out[k] = h[k][:, AP, :].astype(float)
    return out


def weights(d: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Return the normalised Horne weights [time, row, column] and the read-noise share of the variance."""
    prof = np.clip(d["medflux"][AP], 0, None)
    prof = prof / prof.sum(axis=0)
    expected = prof[None] * d["optspec"][:, None, :]
    var = np.abs(expected + d["bg"]) + d["v0"]
    w = prof[None] / var
    return w / np.nansum(w, axis=1, keepdims=True), d["v0"] / var


def main() -> None:
    """Compare the two files named on the command line."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    a, b = load(sys.argv[1]), load(sys.argv[2])
    wa, ra = weights(a)
    wb, rb = weights(b)
    red = a["wave_1d"] > RED_UM
    for name, r in (("A", ra), ("B", rb)):
        say(
            f"run {name}: read-noise share of the extraction variance in the aperture, median "
            f"{np.nanmedian(r[:, :, ~red]):.4f} (5-10 um rows), {np.nanmedian(r[:, :, red]):.4f} (10-12 um rows)"
        )
    say(f"spectrum ratio B/A (the gain ratio): median {np.nanmedian(b['optspec'] / a['optspec']):.4f}")
    fe = (b["opterr"] / b["optspec"]) / (a["opterr"] / a["optspec"]) - 1
    say(
        f"fractional error opterr/optspec, B/A - 1: median {np.nanmedian(fe[:, ~red]):+.4f} (5-10 um), "
        f"{np.nanmedian(fe[:, red]):+.4f} (10-12 um)"
    )
    core = wa > 0.05  # pixels that carry weight
    dw = (wb - wa) / wa
    for label, cols in (("5-10 um", ~red), ("10-12 um", red)):
        sel = core & cols[None, None, :]
        say(
            f"normalised weights B/A - 1 ({label}, pixels with weight > 0.05): median {np.nanmedian(dw[sel]):+.4f}, "
            f"median |.| {np.nanmedian(np.abs(dw[sel])):.4f}, largest |.| {np.nanmax(np.abs(dw[sel])):.4f}"
        )
    na = a["optspec"] / np.nanmedian(a["optspec"], axis=0)
    nb = b["optspec"] / np.nanmedian(b["optspec"], axis=0)
    dn = nb - na
    say(
        f"normalised spectra B - A, rms over time per column: median {np.nanmedian(np.nanstd(dn, axis=0)) * 1e6:.1f} "
        f"ppm (column noise for scale: {np.nanmedian(np.nanstd(na, axis=0)) * 1e6:.0f} ppm)"
    )


if __name__ == "__main__":
    main()
