"""For each FITS file given, print the number of HDUs and how many carry CHECKSUM and DATASUM (headers only)."""

import sys

from astropy.io import fits

for path in sys.argv[1:]:
    with fits.open(path, memmap=True, lazy_load_hdus=False) as hdul:
        n_ck = sum("CHECKSUM" in h.header for h in hdul)
        n_ds = sum("DATASUM" in h.header for h in hdul)
        print(
            path.rsplit("/", 1)[-1],
            "HDUs",
            len(hdul),
            "CHECKSUM",
            n_ck,
            "DATASUM",
            n_ds,
            "CAL_VER",
            hdul[0].header.get("CAL_VER"),
            "DATE",
            hdul[0].header.get("DATE"),
        )
