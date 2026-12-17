"""Compare Stage 3 spectra of a pilot run with the record's (Zenodo 10161743 NIRCam_F322W2_Spectra.h5).

usage: compare_s3.py OURS_SPECDATA_H5 RECORD_H5
Arrays are matched on the detector column (x) and integration. For the optimal and standard spectra it prints the
absolute ratio ours / record, and the difference after each column is divided by its own median over time (the
part a light curve sees), in units of the record's per-point error; where the differences sit is printed by
segment of the visit, by detector-column block and by phase (out of transit before, in, after).
"""

import itertools
import sys

import h5py
import numpy as np

SEGMENTS = (0, 92, 184, 275, 366)  # first integration of each uncal segment, and the end
T1, T4 = 59782.9417, 59783.0613  # first and last contact, BMJD_TDB: Carter et al. 2024 Table 1 orbit, T14 0.1196 d
COLUMN_BLOCKS = 8
AGREE = (1e-4, 1e-3, 1e-2)  # relative-difference limits for the "fraction that agree" lines
WHITE = slice(16, 1630)  # common-column indices of the 2.420-4.025 um white band (x 20-1633)


def load(path: str) -> dict[str, np.ndarray]:
    """Read the arrays the comparison needs from a Stage 3 file."""
    out = {}
    with h5py.File(path) as f:
        for key in ("optspec", "opterr", "optmask", "stdspec", "stdvar", "medflux", "wave_1d", "time", "x"):
            if key in f:
                out[key] = f[key][()]
    return out


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def summary(name: str, rel: np.ndarray) -> None:
    """Print the agreement fractions, median and largest of a relative difference."""
    good = rel[np.isfinite(rel)]
    fracs = ", ".join(f"|d|<{lim:g}: {np.mean(np.abs(good) < lim):.4f}" for lim in AGREE)
    say(
        f"  {name}: n {good.size}, median {np.median(good):+.3e}, median |d| {np.median(np.abs(good)):.3e}, "
        f"largest |d| {np.max(np.abs(good)):.3e}; {fracs}"
    )


def where(name: str, z: np.ndarray, time: np.ndarray, x: np.ndarray) -> None:
    """Print the rms of z by segment, by column block and by phase."""
    seg = [f"{np.sqrt(np.nanmean(z[a:b] ** 2)):.3f}" for a, b in itertools.pairwise(SEGMENTS)]
    blocks = np.array_split(np.arange(z.shape[1]), COLUMN_BLOCKS)
    col = [f"x{x[b[0]]}-{x[b[-1]]}: {np.sqrt(np.nanmean(z[:, b] ** 2)):.3f}" for b in blocks]
    phase = {
        "before": time < T1,
        "in": (time >= T1) & (time <= T4),
        "after": time > T4,
    }
    ph = [f"{k} {np.sqrt(np.nanmean(z[m] ** 2)):.3f}" for k, m in phase.items()]
    say(f"  {name} rms by segment: {', '.join(seg)}")
    say(f"  {name} rms by column block: {'; '.join(col)}")
    say(f"  {name} rms by phase: {', '.join(ph)}")


def main() -> None:
    """Load both files, match columns, print the comparison."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    ours, rec = load(sys.argv[1]), load(sys.argv[2])
    common, io, ir = np.intersect1d(ours["x"], rec["x"], return_indices=True)
    say(f"columns: ours {ours['x'][0]}-{ours['x'][-1]}, record {rec['x'][0]}-{rec['x'][-1]}, common {common.size}")
    say(f"integrations: ours {ours['time'].size}, record {rec['time'].size}")
    dt = (ours["time"] - rec["time"]) * 86400
    say(f"time: ours - record, largest |d| {np.max(np.abs(dt)):.3e} s")
    dw = (ours["wave_1d"][io] - rec["wave_1d"][ir]) * 1e3
    say(f"wavelength: ours - record (nm): median {np.median(dw):+.4f}, largest |d| {np.max(np.abs(dw)):.4f}")
    say(f"optmask: ours masks {int(np.sum(ours['optmask'][:, io]))}, record {int(np.sum(rec['optmask'][:, ir]))}")
    t, x = rec["time"], common
    for flux, err in (("optspec", "opterr"), ("stdspec", "stdvar")):
        a, b = ours[flux][:, io].astype(float), rec[flux][:, ir].astype(float)
        e = rec[err][:, ir].astype(float)
        e = np.sqrt(e) if err == "stdvar" else e
        e = np.where(e > 0, e, np.nan)
        b = np.where(b != 0, b, np.nan)
        say(f"{flux}:")
        summary("ours/record - 1", a / b - 1)
        col_ratio = np.nanmedian(a, axis=0) / np.nanmedian(b, axis=0)
        say(
            f"  column median ratio: median {np.median(col_ratio):.5f}, 5-95% {np.percentile(col_ratio, 5):.5f}-"
            f"{np.percentile(col_ratio, 95):.5f}"
        )
        an, bn = a / np.nanmedian(a, axis=0), b / np.nanmedian(b, axis=0)
        summary("normalised ours - record", an - bn)
        z = (an - bn) / (e / np.nanmedian(b, axis=0))
        say(f"  normalised difference in record errors: rms {np.sqrt(np.nanmean(z**2)):.3f}")
        where("z", z, t, x)
        sa = np.nanstd(np.diff(an, axis=0), axis=0) / np.sqrt(2)
        sb = np.nanstd(np.diff(bn, axis=0), axis=0) / np.sqrt(2)
        say(f"  point-to-point scatter per column, ours / record: median {np.nanmedian(sa / sb):.4f}")
        wa, wb = np.nansum(a[:, WHITE], axis=1), np.nansum(b[:, WHITE], axis=1)
        wa, wb = wa / np.median(wa), wb / np.median(wb)
        say(
            f"  white light curve (columns {x[WHITE][0]}-{x[WHITE][-1]}): point-to-point scatter ours "
            f"{np.std(np.diff(wa)) / np.sqrt(2) * 1e6:.0f} ppm, record "
            f"{np.std(np.diff(wb)) / np.sqrt(2) * 1e6:.0f} ppm; rms of ours - record {np.std(wa - wb) * 1e6:.0f} ppm"
        )
        ea = ours[err][:, io].astype(float)
        ea = np.sqrt(ea) if err == "stdvar" else ea
        say(f"  error ours / record: median {np.nanmedian(ea / e):.5f}")
    if "medflux" in ours and "medflux" in rec:
        ma, mb = ours["medflux"], rec["medflux"]
        say(f"medflux shapes: ours {ma.shape}, record {mb.shape}")
        if ma.shape[0] == mb.shape[0]:
            ma, mb = ma[:, io], mb[:, ir]
            peak = np.argmax(np.nanmedian(mb, axis=1))
            for dy in (0, 3, 6, 10, 15, 20):
                for row in sorted({peak - dy, peak + dy}):
                    if 0 <= row < mb.shape[0]:
                        r = np.nanmedian(ma[row] - mb[row])
                        say(f"  medflux row {row} (peak {dy:+d}): median ours - record {r:+.2f} e-")


if __name__ == "__main__":
    main()
