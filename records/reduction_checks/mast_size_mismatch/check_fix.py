"""Run the shipped checksums_verify (frozen 1df68d8 copy) and a proposed completeness check on the files given,
and compare each file's stored ASDF _fits_hash (headers only) with a fresh one.

usage: check_fix.py OLD_PIPELINE_DIR FILE...   (OLD_PIPELINE_DIR: code/reduction_pipeline of commit 1df68d8, from
`git archive 1df68d8 code`)
"""

import sys
import warnings

sys.path.insert(0, sys.argv[1])
import query_mast  # noqa: E402
from astropy.io import fits  # noqa: E402


def fits_complete(path: str) -> bool:
    """Proposed: True when the file ends exactly where its last HDU ends and that last HDU is the ASDF extension."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(path, memmap=True) as hdul:
            hdul.readall()
            last = hdul[-1]
            info = last.fileinfo()
            end = info["datLoc"] + info["datSpan"]
            with open(path, "rb") as f:
                size = f.seek(0, 2)
            return last.name == "ASDF" and end == size


for path in sys.argv[2:]:
    name = path.rsplit("/", 1)[-1]
    try:
        cv = query_mast.checksums_verify(path)
    except Exception as e:  # report, do not stop
        cv = f"raised {type(e).__name__}: {e}"
    try:
        fc = fits_complete(path)
    except Exception as e:
        fc = f"raised {type(e).__name__}: {e}"
    print(name, "checksums_verify", cv, "fits_complete", fc, flush=True)
    if fc is True:
        from stdatamodels.fits_support import fits_hash

        with fits.open(path, memmap=True) as hdul:
            text = bytes(hdul["ASDF"].data["ASDF_METADATA"][0]).decode("latin-1")
            stored = [ln.split(":", 1)[1].strip() for ln in text.splitlines() if ln.startswith("_fits_hash:")][0]
            print("   _fits_hash stored == recomputed:", stored == fits_hash(hdul))
