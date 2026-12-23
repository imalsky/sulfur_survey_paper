"""Shared: project Gaia DR3 neighbours of a SOSS host to detector-pixel offsets from the target, at the visit's epoch."""
import csv, glob, numpy as np
from astropy.io import fits
D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
O = "/home/imalsky/tmp/claude-7011/-home-imalsky-VULCAN-Project/20c05fdd-7ab8-5de7-9745-29dcb471898a/scratchpad/recipe/B_stars/"
SCALE = 0.0658  # arcsec per NIRISS pixel (JDox NIRISS; the shift of WASP-96b's field star checks it)
# One rotation and scale for every visit, from the only published shift: WASP-96b's field star at (-510, -21) px (Radica et al. 2023 sec. 2.2.4.2),
# where the header geometry gives RAW96. Set GEO = (1, 0) for the header geometry alone.
RAW96 = (-505.8, -17.0)
GEO = (1.0, 0.0)   # header geometry: the zoom of TOI-1130b and WASP-39b favours it over WASP-96b's rotation, so that shift is used for WASP-96b's star only
PUBLISHED = {"4990044874536787328": (-510.0, -21.0)}
HOST = {"HAT-P-12b": "HAT-P-12", "WASP-107b": "WASP-107", "WASP-39b": "WASP-39", "WASP-96b": "WASP-96", "TOI-1130b": "TOI-1130", "WASP-166b": "WASP-166"}

POS = {"HAT-P-12b": (209.3885, 43.4933), "WASP-107b": (188.3863, -10.1462), "WASP-39b": (217.3266, -3.4445), "WASP-96b": (1.0466, -47.3606),
       "WASP-166b": (144.8750, -20.9824), "TOI-1130b": (286.3760, -41.4377)}

def f(v):
    try: return float(v)
    except ValueError: return np.nan

def header(v):
    """PA_APER (deg E of N of the detector's y axis), year, PWCPOS; from the raw file, or MAST-equivalent stage file."""
    g = sorted(glob.glob(D + v + "_SOSS/uncal/*seg001*uncal.fits"))
    if not g: return None
    with fits.open(g[0]) as h:
        return h[1].header["PA_APER"], 2000 + (h[0].header["EXPSTART"] - 51544.5) / 365.25, h[0].header["PWCPOS"]

def gaia(name, year):
    rows = list(csv.DictReader(open(O + f"gaia/gaia_{name}.csv")))
    r = {k: np.array([f(x[k]) for x in rows]) for k in rows[0] if k not in ("source_id", "SOURCE_ID")}
    ids = [x.get("source_id") or x.get("SOURCE_ID") for x in rows]
    dt = year - 2016.0
    dec = r["dec"] + np.nan_to_num(r["pmdec"]) * dt / 3.6e6
    ra = r["ra"] + np.nan_to_num(r["pmra"]) * dt / 3.6e6 / np.cos(np.radians(r["dec"]))
    return ids, ra, dec, r

def offsets(v, pa, year, tgt_id=None):
    ids, ra, dec, r = gaia(HOST[v], year)
    g = r["phot_g_mean_mag"]
    R0, D0 = POS[v]; c = np.hypot((ra - R0) * np.cos(np.radians(dec)), dec - D0) * 3600
    t = tgt_id if tgt_id is not None else np.nanargmin(np.where(c < 8, g, 99))
    E = (ra - ra[t]) * np.cos(np.radians(dec[t])) * 3600; N = (dec - dec[t]) * 3600
    p = np.radians(pa)
    y = N * np.cos(p) + E * np.sin(p); x = -E * np.cos(p) + N * np.sin(p)
    x, y = x / SCALE, y / SCALE
    x, y = GEO[0] * x - GEO[1] * y, GEO[1] * x + GEO[0] * y
    for i, s in enumerate(ids):
        if s in PUBLISHED: x[i], y[i] = PUBLISHED[s]
    return ids, x, y, r, t
