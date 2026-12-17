"""Cut an uncal segment to a run of its integrations, for a quick Stage 1 test, and list its CRDS references.

usage:
  cut_uncal.py cut UNCAL OUT FIRST COUNT     FIRST is the 0-based integration index within the file
  cut_uncal.py refs UNCAL                    print the superbias, linearity and saturation files CRDS selects
"""

import logging
import sys
from pathlib import Path

import crds
from astropy.io import fits
from jwst import datamodels

LOG = logging.getLogger("cut_uncal")
PER_INT_TABLES = ("INT_TIMES",)  # binary tables with one row per integration
PER_INT_IMAGES = ("SCI", "ZEROFRAME")  # images whose first axis is the integration


def cut(src: Path, out: Path, first: int, count: int) -> None:
    """Write integrations ``first .. first + count - 1`` of ``src`` to ``out`` and set INTSTART and INTEND."""
    with fits.open(src) as h:
        nint = h["SCI"].data.shape[0]
        if first < 0 or count < 1 or first + count > nint:
            raise ValueError(f"integrations {first}..{first + count - 1} are not inside 0..{nint - 1}")
        start = h[0].header["INTSTART"] + first
        h[0].header["INTSTART"] = start
        h[0].header["INTEND"] = start + count - 1
        for name in PER_INT_IMAGES:
            if name in h:
                h[name].data = h[name].data[first : first + count].copy()
        for name in PER_INT_TABLES:
            if name in h:
                rows = h[name].data
                keep = (rows["integration_number"] >= start) & (rows["integration_number"] < start + count)
                h[name].data = rows[keep]
        h.writeto(out)
    LOG.info("wrote %s: integrations %d..%d", out, start, start + count - 1)


def refs(src: Path) -> None:
    """Print the CRDS superbias, linearity and saturation files for ``src`` (CRDS_PATH and CRDS_SERVER_URL set)."""
    with datamodels.open(src) as m:
        params = m.get_crds_parameters()
    for kind, path in sorted(
        crds.getreferences(params, reftypes=["superbias", "linearity", "saturation"], observatory="jwst").items()
    ):
        if not Path(path).is_file():
            raise FileNotFoundError(f"CRDS named {path} for {kind}, but it is not on disk")
        LOG.info("%s %s", kind, path)


def main() -> None:
    """Dispatch the two commands."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    a = sys.argv[1:]
    if len(a) == 5 and a[0] == "cut":
        cut(Path(a[1]), Path(a[2]), int(a[3]), int(a[4]))
    elif len(a) == 2 and a[0] == "refs":
        refs(Path(a[1]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
