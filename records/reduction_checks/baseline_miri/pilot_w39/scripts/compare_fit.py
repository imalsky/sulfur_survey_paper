"""Compare least-squares depths of WASP-39b MIRI with the record's spectra and with another run of ours.

usage: compare_fit.py STAGE5_DIR [REFERENCE_STAGE5_DIR]

STAGE5_DIR holds the chunk folders of one Stage 5 run (each with S5_lsq_fitparams_ch*.csv). Without a reference:
our depths (rp^2) against the record's Eureka! spectrum, per bin and summed over 5-10 um and 10-12 um (mean,
rms and largest difference in ppm and in the record's errors, median |difference|/error), then the 10-12 um
depths of ours, the record's Eureka!, SPARTA and Tiberius spectra side by side. With a reference: the change in
depth per bin from the reference run (the one-at-a-time steps), in ppm and in the record's errors.
"""

import csv
import pathlib
import sys

import h5py
import numpy as np

SPECTRA = pathlib.Path(__file__).resolve().parents[5] / (
    "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
    "Figure2_Spectra/spectra"
)
FILES = {
    "Eureka!": "Eureka!-wasp-39b-spectrum.h5",
    "SPARTA": "SPARTA-wasp39b-spectrum.h5",
    "Tiberius": "Tiberius-wasp-39b-spectrum.h5",
}
NCHAN = 28
PPM = 1e6
FIT_EDGE_UM = 10.0  # the survey fits MIRI bins wholly inside 5.0-10.0 um (methods.md "Data")


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def depths(folder: pathlib.Path) -> np.ndarray:
    """Return rp^2 of every channel (NaN where a channel has no fit table), in ppm."""
    out = np.full(NCHAN, np.nan)
    for table in folder.glob("*/S5_*/ap*_bg*/S5_lsq_fitparams_ch*.csv"):
        ch = int(table.stem.split("_ch")[-1])
        with table.open() as f:
            values = {r["Parameter"]: float(r["Mean"]) for r in csv.DictReader(f)}
        out[ch] = values["rp"] ** 2 * PPM
    return out


def spectrum(name: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return wavelength, depth and error (ppm) of one published spectrum, sorted by wavelength."""
    with h5py.File(SPECTRA / FILES[name]) as h:
        w, d, e = (np.asarray(h[k][()], dtype=float) for k in ("wavelength", "dppm", "dppm_error"))
    order = np.argsort(w)
    return w[order], d[order], e[order]


def summary(label: str, diff: np.ndarray, err: np.ndarray) -> None:
    """Print mean, rms, largest of diff in ppm and in errors, and median |diff|/err."""
    ok = np.isfinite(diff)
    z = diff[ok] / err[ok]
    big = np.argmax(np.abs(diff[ok]))
    say(
        f"{label:10s} n={ok.sum():2d}  mean {diff[ok].mean():+7.1f} ppm  rms {np.sqrt(np.mean(diff[ok] ** 2)):6.1f} ppm"
        f"  largest {diff[ok][big]:+7.1f} ppm ({z[big]:+.2f} err)  mean {z.mean():+.3f} err  median |d|/err "
        f"{np.median(np.abs(z)):.3f}"
    )


def main() -> None:
    """Compare the run(s) named on the command line."""
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    ours = depths(pathlib.Path(sys.argv[1]))
    w, rec, err = spectrum("Eureka!")
    blue, red = w < FIT_EDGE_UM, w > FIT_EDGE_UM
    if len(sys.argv) == 3:
        ref = depths(pathlib.Path(sys.argv[2]))
        diff = ours - ref
        say(f"{sys.argv[1]} minus {sys.argv[2]} (errors: the record's Eureka! spectrum)")
        say("per bin ppm: " + " ".join(f"{x:+.0f}" for x in diff))
    else:
        diff = ours - rec
        say(f"{sys.argv[1]} minus the record's Eureka! spectrum")
        for i in range(NCHAN):
            say(f"  {w[i]:6.3f} um  ours {ours[i]:8.1f}  record {rec[i]:8.1f} +- {err[i]:5.1f}  d {diff[i]:+7.1f}")
    summary("5-10 um", diff[blue], err[blue])
    summary("10-12 um", diff[red], err[red])
    summary("all", diff, err)
    if len(sys.argv) == 2:
        say("10-12 um depths (ppm): ours, Eureka!, SPARTA, Tiberius (each +- error where published)")
        others = {k: spectrum(k) for k in ("SPARTA", "Tiberius")}
        for i in np.flatnonzero(red):
            row = f"  {w[i]:6.3f}  {ours[i]:8.1f}  {rec[i]:8.1f}+-{err[i]:4.0f}"
            for wo, do, eo in others.values():
                j = np.flatnonzero(np.abs(wo - w[i]) < 1e-3)
                row += f"  {do[j[0]]:8.1f}+-{eo[j[0]]:4.0f}" if j.size else "       --       "
            say(row)
        for k, (wo, do, _eo) in others.items():
            j = np.array([np.flatnonzero(np.abs(wo - x) < 1e-3)[0] if np.any(np.abs(wo - x) < 1e-3) else -1 for x in w])
            have = j >= 0
            summary(f"vs {k} 5-10", (ours - np.where(have, do[j], np.nan))[blue], err[blue])
            summary(f"vs {k} 10-12", (ours - np.where(have, do[j], np.nan))[red], err[red])
        for label, (lo, hi) in (("9-10", (9, 10)), ("10-11", (10, 11)), ("10-12", (10, 12))):
            sel = (w > lo) & (w < hi)
            say(f"weighted mean depth {label} um: ours {np.average(ours[sel], weights=err[sel] ** -2):.1f} ppm")


if __name__ == "__main__":
    main()
