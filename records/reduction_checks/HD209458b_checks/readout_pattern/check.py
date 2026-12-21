"""Readout pattern of the two HD 209458b NIRCam visits, from the raw file headers.

Usage: python -I -E -s check.py PAPER_DIR  (Eureka! Python; writes to stdout)
"""
import sys
from pathlib import Path

from astropy.io import fits


def main(paper: Path) -> None:
    for visit in ("HD209458b_F444W", "HD209458b_F322W2"):
        for f in sorted((paper / "data/inhouse_reductions" / visit / "uncal").glob("*_uncal.fits")):
            h = fits.getheader(f)
            print(visit, f.name, h["READPATT"], "NFRAMES", h["NFRAMES"], "GROUPGAP", h["GROUPGAP"],
                  "NGROUPS", h["NGROUPS"])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
