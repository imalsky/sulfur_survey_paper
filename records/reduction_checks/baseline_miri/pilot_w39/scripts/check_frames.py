"""Compare a Stage 3 frame of ours with the record's published Eureka! science and background frames.

usage: check_frames.py FLUXDATA.h5

The record publishes one background-subtracted science frame and its background (Eureka!_science.npy and
Eureka!_bkd.npy, 49 x 253: detector columns 11-59 by detector rows 392 down to 140) from an integration it does
not name. This finds the integration of ours whose frame matches best, then prints the relative difference of
the science frame and the background per detector row, and which background rows reproduce the record's
background: the mean of the record's science frame over a row set is zero where that set was the fit region.
"""

import pathlib
import sys

import h5py
import numpy as np

FRAMES = pathlib.Path(__file__).resolve().parents[5] / (
    "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
    "ExtendedFigure1_BackgroundModeling_Subtraction"
)
SRC, HW = 25, 11  # trace row in the window and the record's bg_hw
APERTURE = slice(SRC - 5, SRC + 6)


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def main() -> None:
    """Compare the file named on the command line."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    sci = np.load(FRAMES / "Eureka!_science.npy").astype(float)
    bkd = np.load(FRAMES / "Eureka!_bkd.npy").astype(float)
    for label, start in (("0.9, s+h+1", SRC + HW + 1), ("1.4, s+h+2", SRC + HW + 2)):
        rows = np.r_[0 : SRC - HW, start : sci.shape[0]]
        resid = np.median(np.abs(sci[rows].mean(0)))
        say(f"record frame, mean over background rows {label}: median |mean| {resid:.3f} e")
    with h5py.File(sys.argv[1]) as h:
        flux, bg, mask = h["flux"][()], h["bg"][()], h["mask"][()].astype(bool)
        time = h["time"][()]
        cols, rows_det = h["y"][()], h["x"][()]
    ap = np.s_[:, APERTURE, :]
    score = np.nanmedian(np.abs(flux[ap] - sci[None, APERTURE, :]) / np.abs(sci[None, APERTURE, :]), axis=(1, 2))
    i = int(np.nanargmin(score))
    say(
        f"best-matching integration of ours: index {i} (time {time[i]:.6f} BMJD), median |relative difference| "
        f"in the aperture {score[i]:.4f}; next best {np.sort(score)[1]:.4f}"
    )
    say(f"our window: detector columns {cols[0]}-{cols[-1]}, detector rows {rows_det[0]} down to {rows_det[-1]}")
    rel = (flux[i] - sci) / np.abs(sci)
    say(
        f"science frame, aperture rows: median rel. diff {np.nanmedian(rel[APERTURE]):+.4f}, median |rel| "
        f"{np.nanmedian(np.abs(rel[APERTURE])):.4f}, pixels masked by ours {int(mask[i][APERTURE].sum())}"
    )
    dbg = bg[i, 0] - bkd[0]
    say(
        f"background (ours minus record, electrons per pixel): median {np.median(dbg):+.2f}, 5-95 % "
        f"{np.percentile(dbg, 5):+.2f} to {np.percentile(dbg, 95):+.2f}; record median level {np.median(bkd):.1f}"
    )
    by_rows = np.array_split(np.arange(sci.shape[1]), 8)
    say(
        "background difference / record level by detector-row block (red end first): "
        + " ".join(f"{np.median(dbg[b] / bkd[0, b]):+.4f}" for b in by_rows)
    )


if __name__ == "__main__":
    main()
