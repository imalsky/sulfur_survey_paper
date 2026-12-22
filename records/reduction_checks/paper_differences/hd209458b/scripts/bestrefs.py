"""Best reference files for the seg001 uncal header under two CRDS contexts (server lookup, mappings cached in
item2/crds, no reference files downloaded). usage: bestrefs.py UNCAL CTX [CTX ...]"""
import sys
import crds
from astropy.io import fits
hdr = {}
with fits.open(sys.argv[1]) as h:
    for ext in (0, 1):
        hdr.update({k: v for k, v in h[ext].header.items() if k and not k.startswith(("COMMENT", "HISTORY"))})
types = ["dark", "gain", "linearity", "mask", "readnoise", "saturation", "superbias", "refpix", "flat", "photom", "specwcs", "wavelengthrange", "distortion", "persat", "trapdensity", "trappars", "area", "filteroffset", "regions", "sirskernel"]
for ctx in sys.argv[2:]:
    r = crds.getrecommendations(hdr, reftypes=types, context=ctx, observatory="jwst")
    print(ctx)
    for k in sorted(r):
        print(f"  {k:16s} {r[k]}")
