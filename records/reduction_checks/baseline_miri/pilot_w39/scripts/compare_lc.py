"""Compare our Stage 4 light curves of WASP-39b MIRI with the record's published Eureka! light curves.

usage: compare_lc.py OURS_LCDATA.h5 [RECORD_LC_FOLDER]

The record's curves (28 channels x 1770 integrations, the first 9 of 1779 removed, NaN where its 4 sigma clip
masked) are matched to ours by time. Each curve is divided by its own median over the points both keep, so a
difference of units (gain, DN or electrons) drops out; that ratio is printed apart. Per channel: the median and
rms of the relative flux difference, in parts per million and in units of the record's point error, the
relative difference of the fractional errors, the points masked by one side only, and where the differences sit
in time. The same for the white-light curve.
"""

import pathlib
import sys

import h5py
import numpy as np

RECORD_LC = pathlib.Path(__file__).resolve().parents[5] / (
    "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
    "Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves"
)
BJD_MINUS_BMJD = 2400000.5
MATCH_S = 1.0  # largest time difference of a matched pair, seconds
NCHAN = 28
PPM = 1e6


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def compare(name: str, ours: np.ndarray, oerr: np.ndarray, omask: np.ndarray, rec: np.ndarray, rerr: np.ndarray):
    """Print the comparison of one matched curve; return (rms ppm, rms in record errors, median error ratio - 1)."""
    rkeep = np.isfinite(rec)
    okeep = ~omask & np.isfinite(ours)
    both = rkeep & okeep
    on, rn = ours / np.median(ours[both]), rec / np.median(rec[both])
    d = on[both] / rn[both] - 1
    frac_err = rerr[both] / rec[both]
    z = d / frac_err
    eratio = (oerr[both] / ours[both]) / frac_err - 1
    n = both.sum()
    q = np.array_split(np.arange(n), 4)
    by_quarter = [float(np.std(d[i]) * PPM) for i in q]
    say(
        f"{name:9s} units ours/record {np.median(ours[both] / rec[both]):8.4f} | "
        f"flux d median {np.median(d) * PPM:+8.1f} "
        f"rms {np.std(d) * PPM:7.1f} ppm, max {np.abs(d).max() * PPM:7.0f} ppm | in record errors rms {np.std(z):.3f} "
        f"max {np.abs(z).max():.2f} | frac. error ours/record - 1 median {np.median(eratio):+.4f} | masked ours only "
        f"{int((rkeep & ~okeep).sum())}, record only {int((okeep & ~rkeep).sum())} | rms ppm by time quarter "
        f"{[round(v) for v in by_quarter]}"
    )
    return float(np.std(d) * PPM), float(np.std(z)), float(np.median(eratio))


def main() -> None:
    """Compare the files named on the command line."""
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    folder = pathlib.Path(sys.argv[2]) if len(sys.argv) == 3 else RECORD_LC
    with (
        h5py.File(sys.argv[1]) as o,
        h5py.File(folder / "Eureka!_reduction-spectroscopic-light-curves.h5") as s,
        h5py.File(folder / "Eureka!-white-light-curve.h5") as w,
    ):
        otime = o["time"][()] + BJD_MINUS_BMJD
        rtime = s["time"][()]
        idx = np.abs(otime[None, :] - rtime[:, None]).argmin(axis=1)  # nearest time of ours to each of the record
        gap = np.abs(otime[idx] - rtime) * 86400
        if gap.max() > MATCH_S:
            raise ValueError(f"{int((gap > MATCH_S).sum())} record times have no match within {MATCH_S} s")
        say(
            f"matched {rtime.size} record integrations to ours (ours {otime.size}); first matched index {idx[0]}, "
            f"largest time gap {gap.max():.2e} s"
        )
        olow, ohi = o["wave_low"][()], o["wave_hi"][()]
        rmid = np.array([s[f"w_{i:04d}"][()] for i in range(NCHAN)])
        say(f"bin centres: largest difference {np.abs((olow + ohi) / 2 - rmid).max():.2e} um")
        omask = o["mask"][()].astype(bool)
        rows = np.array(
            [
                compare(
                    f"{rmid[i]:.3f}um",
                    o["data"][i, idx],
                    o["err"][i, idx],
                    omask[i, idx],
                    s[f"f_{i:04d}"][()],
                    s[f"fe_{i:04d}"][()],
                )
                for i in range(NCHAN)
            ]
        )
        for label, sel in (("5-10 um", rmid < 10), ("10-12 um", rmid > 10)):
            say(
                f"{label}: rms flux difference median {np.median(rows[sel, 0]):.1f} ppm "
                f"({np.median(rows[sel, 1]):.3f} record errors); fractional error ratio - 1 median "
                f"{np.median(rows[sel, 2]):+.4f}"
            )
        compare(
            "white",
            o["flux_white"][idx],
            o["err_white"][idx],
            o["mask_white"][()].astype(bool)[idx],
            w["flux"][()],
            w["flux_error"][()],
        )


if __name__ == "__main__":
    main()
