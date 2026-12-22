"""Best references for segment 1's header under several CRDS contexts (no download of references)."""
import sys
import crds
from astropy.io import fits
f = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F444W/uncal/jw01185017001_04103_00001-seg001_nrcalong_uncal.fits"
h = dict(fits.getheader(f, 0)); h.update(dict(fits.getheader(f, 1)))
hdr = {k: v for k, v in h.items() if isinstance(v, (str, int, float, bool))}
types = ["dark", "gain", "linearity", "mask", "readnoise", "saturation", "superbias", "flat", "specwcs", "distortion", "photom", "refpix", "area"]
for ctx in sys.argv[1:]:
    r = crds.getrecommendations(hdr, reftypes=types, context=ctx, observatory="jwst")
    print(ctx, {k: r.get(k) for k in types}, flush=True)
