"""Compare a pilot Stage 4 light-curve file with the record's R100 file (49 channels, 366 integrations).

usage: compare_s4.py OURS_LCDATA_H5 RECORD_LCDATA_H5
Prints, per array: the absolute flux ratio, the light curves after each channel is divided by its median (what a
fit sees), in units of the record's per-point error, the masks, the errors, the scatter and the LD tables.
"""

import sys

import h5py
import numpy as np

T1, T4 = 59782.9417, 59783.0613  # first and last contact, BMJD_TDB: Carter et al. 2024 Table 1 orbit, T14 0.1196 d
PPM = 1e6


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def main() -> None:
    """Load both files and print the comparison."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
        o = {k: a[k][()] for k in ("data", "err", "mask", "time", "wave_low", "wave_hi", "exotic-ld_quad")}
        r = {k: b[k][()] for k in ("data", "err", "mask", "time", "wave_low", "wave_hi", "exotic-ld_quad")}
    say(f"shape ours {o['data'].shape}, record {r['data'].shape}")
    for k in ("wave_low", "wave_hi", "time", "exotic-ld_quad"):
        say(f"  {k}: largest |ours - record| {np.max(np.abs(o[k] - r[k])):.3e}")
    mo, mr = o["mask"].astype(bool), r["mask"].astype(bool)
    say(f"mask: ours {mo.sum()}, record {mr.sum()}, both {np.sum(mo & mr)}")
    keep = ~mo & ~mr
    ratio = np.where(keep, o["data"] / r["data"], np.nan)
    say(
        f"flux ours/record: median {np.nanmedian(ratio):.5f}, per channel 5-95% "
        f"{np.percentile(np.nanmedian(ratio, axis=1), 5):.5f}-{np.percentile(np.nanmedian(ratio, axis=1), 95):.5f}"
    )
    on = o["data"] / np.nanmedian(np.where(keep, o["data"], np.nan), axis=1, keepdims=True)
    rn = r["data"] / np.nanmedian(np.where(keep, r["data"], np.nan), axis=1, keepdims=True)
    en = r["err"] / np.nanmedian(np.where(keep, r["data"], np.nan), axis=1, keepdims=True)
    d = np.where(keep, on - rn, np.nan)
    z = d / en
    say(
        f"normalised ours - record: median {np.nanmedian(d) * PPM:+.1f} ppm, rms {np.sqrt(np.nanmean(d**2)) * PPM:.1f}"
        f" ppm, rms in record errors {np.sqrt(np.nanmean(z**2)):.3f}, fraction within 0.1 error "
        f"{np.nanmean(np.abs(z) < 0.1):.4f}, within 1 error {np.nanmean(np.abs(z) < 1):.4f}"
    )
    t = r["time"]
    for name, m in (("before", t < T1), ("in transit", (t >= T1) & (t <= T4)), ("after", t > T4)):
        say(f"  mean normalised difference {name}: {np.nanmean(d[:, m]) * PPM:+.1f} ppm")
    say(
        "  per channel rms (ppm), first/mid/last: "
        + ", ".join(f"{np.sqrt(np.nanmean(d[i] ** 2)) * PPM:.0f}" for i in (0, d.shape[0] // 2, d.shape[0] - 1))
    )
    so = np.nanstd(np.diff(np.where(keep, on, np.nan), axis=1), axis=1, ddof=1) / np.sqrt(2)
    sr = np.nanstd(np.diff(np.where(keep, rn, np.nan), axis=1), axis=1, ddof=1) / np.sqrt(2)
    say(
        f"point-to-point scatter ours/record: median {np.nanmedian(so / sr):.4f}, range {np.nanmin(so / sr):.4f}-"
        f"{np.nanmax(so / sr):.4f}"
    )
    eo = o["err"] / np.nanmedian(np.where(keep, o["data"], np.nan), axis=1, keepdims=True)
    say(f"normalised error ours/record: median {np.nanmedian(eo / en):.4f}")


if __name__ == "__main__":
    main()
