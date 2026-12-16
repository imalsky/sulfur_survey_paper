"""Print the table layout and selected header keywords of each FITS spectrum in a folder.

Usage: inspect_sed.py <folder>
"""

import glob, sys
from astropy.io import fits

for f in sorted(glob.glob(sys.argv[1] + "/*.fits")):
    with fits.open(f) as h:
        h0 = h[0].header
        d = h[1].data
        c = h[1].columns
        print(
            f.split("/")[-1].split("_")[4],
            len(d),
            c.names,
            [u for u in c.units],
            float(d["WAVELENGTH"].min()),
            float(d["WAVELENGTH"].max()),
            {k: h0.get(k) for k in ["TEFF", "TEFF_REF", "STAR", "TARGNAME", "DISTANCE", "RADIUS"]},
            [k for k in h0.keys() if "TEFF" in k.upper() or "TEMP" in k.upper()],
        )
