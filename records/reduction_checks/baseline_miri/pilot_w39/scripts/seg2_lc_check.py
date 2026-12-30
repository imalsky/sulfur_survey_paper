"""Compare our light curves with the record's over the integrations of its one published segment (201-396).

usage: seg2_lc_check.py LCDATA.h5 [LCDATA.h5 ...]

Each file's channels are matched to the record's published Eureka! light curves by time, inside the integrations
the record's seg002 calints hold (BMJD of its INT_TIMES), and each curve is divided by its own median over the
points both keep. Prints the median over the 5-10 um channels and over the 10-12 um channels of the rms
difference, in ppm and in the record's point errors. Run on the Stage 4 of Eureka! 1.4 on the record's own
calints, it isolates Stages 3-4 (Eureka! 0.9 against 1.4) from Stages 1-2.
"""

import pathlib
import sys

import h5py
import numpy as np
from astropy.io import fits

RECORD = pathlib.Path(__file__).resolve().parents[5] / (
    "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
)
RECORD_LC = RECORD / "Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves"
RECORD_CALINTS = (
    RECORD / "ExtendedFigure1_BackgroundModeling_Subtraction/jw02783001001_04103_00001-seg002_mirimage_calints.fits"
)
BJD_MINUS_BMJD = 2400000.5
MATCH_S = 1.0
PPM = 1e6
NCHAN = 28


def main() -> None:
    """Print the comparison for each file."""
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    t = fits.getdata(RECORD_CALINTS, "INT_TIMES")["int_mid_BJD_TDB"] + BJD_MINUS_BMJD
    with h5py.File(RECORD_LC / "Eureka!_reduction-spectroscopic-light-curves.h5") as s:
        rtime = s["time"][()]
        rflux = np.array([s[f"f_{c:04d}"][()] for c in range(NCHAN)])
        rerr = np.array([s[f"fe_{c:04d}"][()] for c in range(NCHAN)])
        wave = np.array([float(s[f"w_{c:04d}"][()]) for c in range(NCHAN)])
    inside = (rtime >= t.min() + 1 / 86400) & (rtime <= t.max())  # integrations 202-400 of the record's 201-400
    blue = (wave > 5.0) & (wave < 10.0)
    for path in sys.argv[1:]:
        with h5py.File(path) as o:
            otime, oflux, omask = o["time"][()] + BJD_MINUS_BMJD, o["data"][()], o["mask"][()].astype(bool)
        idx = np.abs(otime[None, :] - rtime[inside][:, None]).argmin(axis=1)
        gap = np.abs(otime[idx] - rtime[inside]) * 86400
        keep = gap < MATCH_S
        rms, z = [], []
        for c in range(rflux.shape[0]):
            r, e = rflux[c][inside][keep], rerr[c][inside][keep]
            ours = np.where(omask[c][idx][keep], np.nan, oflux[c][idx][keep])
            both = np.isfinite(r) & np.isfinite(ours)
            d = ours[both] / np.median(ours[both]) - r[both] / np.median(r[both])
            rms.append(np.std(d) * PPM)
            z.append(np.std(d / (e[both] / np.median(r[both]))))
        rms, z = np.array(rms), np.array(z)
        print(  # noqa: T201
            f"{path}\n  matched {int(keep.sum())} of {int(inside.sum())}; "
            f"5-10 um median rms {np.median(rms[blue]):.0f} ppm "
            f"({np.median(z[blue]):.3f} record errors); 10-12 um {np.median(rms[~blue]):.0f} ppm "
            f"({np.median(z[~blue]):.3f})"
        )


if __name__ == "__main__":
    main()
