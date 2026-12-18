"""For each FITS file given: its HDUs (offsets, header and data sizes, CHECKSUM/DATASUM and their verification),
the bytes after the last HDU, and what query_mast.checksums_verify would decide and why.
"""

import sys
import warnings

from astropy.io import fits

for path in sys.argv[1:]:
    print("==", path)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with fits.open(path, checksum=True, memmap=True) as hdul:
            end = 0
            for i, hdu in enumerate(hdul):
                info = hdu.fileinfo()
                h = hdu.header
                has = ("CHECKSUM" in h, "DATASUM" in h)
                vc = hdu.verify_checksum() if has[0] else None
                vd = hdu.verify_datasum() if has[1] else None
                end = info["datLoc"] + info["datSpan"]
                print(
                    i,
                    type(hdu).__name__,
                    h.get("EXTNAME"),
                    "hdrLoc",
                    info["hdrLoc"],
                    "datLoc",
                    info["datLoc"],
                    "datSpan",
                    info["datSpan"],
                    "BITPIX",
                    h.get("BITPIX"),
                    "NAXIS",
                    [h.get(f"NAXIS{k}") for k in range(1, (h.get("NAXIS") or 0) + 1)],
                    "BZERO",
                    h.get("BZERO"),
                    "CHECKSUM",
                    h.get("CHECKSUM"),
                    "DATASUM",
                    h.get("DATASUM"),
                    "verify_checksum",
                    vc,
                    "verify_datasum",
                    vd,
                    "header_cards",
                    len(h),
                )
            print("end of last HDU", end)
    for w in caught:
        print("WARNING:", w.category.__name__, str(w.message)[:300])
    with open(path, "rb") as f:
        f.seek(0, 2)
        size = f.tell()
        print("file size", size, "bytes after last HDU", size - end)
        if size > end:
            f.seek(end)
            tail = f.read(min(size - end, 2880))
            print("tail distinct bytes", sorted(set(tail))[:20], "first 160:", tail[:160])
