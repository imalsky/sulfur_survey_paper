"""Header keywords that set the pipeline wavelength map of each NIRCam visit, read from MAST without the data.

usage: visit_headers.py OUT_CSV > visit_headers.log

Fetches the first HEAD_BYTES bytes of each visit's first uncal segment (an HTTP range request) and reads the
primary header and the SCI header that follows it (the primary HDU holds no data). XREF_SCI and YREF_SCI set the
direct-image source position the specwcs models are evaluated at; X_OFFSET is an offset special requirement
(extract_2d moves the source by it); VELOSYS is the barycentric correction jwst applies to the wavelengths.
"""

import io
import sys
import urllib.request

import pandas as pd
from astropy.io import fits

HEAD_BYTES = 400_000
URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/{}"
VISITS = {  # target: first uncal segment (names from MAST, query_mast.py list)
    "WASP-39b_F322W2": "jw01366002001_04103_00001-seg001_nrcalong_uncal.fits",
    "HD209458b_F322W2": "jw01274002001_04103_00001-seg001_nrcalong_uncal.fits",
    "HD209458b_F444W": "jw01274003001_04103_00001-seg001_nrcalong_uncal.fits",
    "HD189733b_F322W2": "jw01633004001_04103_00001-seg001_nrcalong_uncal.fits",
    "HD189733b_F444W": "jw01633005001_04103_00001-seg001_nrcalong_uncal.fits",
    "WASP-80b_F322W2": "jw01185002001_04103_00001-seg001_nrcalong_uncal.fits",
    "WASP-80b_F444W": "jw01185103001_03104_00001-seg001_nrcalong_uncal.fits",
    "WASP-107b_F322W2": "jw01185008001_04103_00001-seg001_nrcalong_uncal.fits",
    "WASP-107b_F444W": "jw01185009001_04103_00001-seg001_nrcalong_uncal.fits",
    "GJ3470b_F322W2": "jw01185016001_04103_00001-seg001_nrcalong_uncal.fits",
    "GJ3470b_F444W": "jw01185017001_04103_00001-seg001_nrcalong_uncal.fits",
}
PRIMARY = [
    "DATE-OBS",
    "FILTER",
    "PUPIL",
    "SUBARRAY",
    "SUBSTRT1",
    "SUBSIZE1",
    "SUBSTRT2",
    "SUBSIZE2",
    "APERNAME",
    "XOFFSET",
    "YOFFSET",
    "SDP_VER",
]
SCI = ["XREF_SCI", "YREF_SCI", "VELOSYS"]


def headers(raw: bytes) -> tuple[fits.Header, fits.Header]:
    """The primary header and the next one, from the first bytes of a FITS file."""
    buf = io.BytesIO(raw)
    first = fits.Header.fromfile(buf)
    if first.get("NAXIS", 0) != 0:
        raise SystemExit("the primary HDU holds data; the SCI header is not next")
    return first, fits.Header.fromfile(buf)


def main() -> None:
    """Fetch, read and write the table."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    rows = []
    for target, name in VISITS.items():
        req = urllib.request.Request(URL.format(name), headers={"Range": f"bytes=0-{HEAD_BYTES - 1}"})
        with urllib.request.urlopen(req, timeout=120) as r:
            raw = r.read()
        p, s = headers(raw)
        if s.get("EXTNAME") != "SCI":
            raise SystemExit(f"{name}: second header is {s.get('EXTNAME')}, not SCI")
        row = {"target": target, "file": name} | {k: p.get(k) for k in PRIMARY} | {k: s.get(k) for k in SCI}
        rows.append(row)
        print(", ".join(f"{k}={v}" for k, v in row.items()))
    pd.DataFrame(rows).to_csv(sys.argv[1], index=False)


if __name__ == "__main__":
    main()
