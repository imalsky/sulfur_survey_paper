import sys
from astropy.io import fits
with fits.open(sys.argv[1]) as h:
    h.info()
    hd = h[0].header
    for k in ("NINTS", "INTSTART", "INTEND", "NGROUPS", "EXSEGNUM", "EXSEGTOT", "READPATT"):
        print(k, hd.get(k))
    print(h["INT_TIMES"].data[:2], len(h["INT_TIMES"].data))
