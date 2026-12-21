"""Estimate, from the archive rateints and CRDS references, how many aperture pixels reach exoTEDRF's custom
saturation threshold (80 % of 61537 DN NRS1 / 60000 DN NRS2, applied to RAW counts incl. bias, plus 1-pixel
neighbours) versus the CRDS saturation reference used by the jwst pipeline; and the flux share of those pixels."""
import glob, os
import numpy as np
from astropy.io import fits
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
REF = "/scratch/imalsky/crds_cache/references/jwst/nirspec/"
for DET, sat_exo in (("nrs1", 0.8 * 61537), ("nrs2", 0.8 * 60000)):
    files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
    h = fits.getheader(files[0])
    refs = {k: h.get(k) for k in ("R_SATURA", "R_SUPERB", "R_LINEAR", "R_GAIN", "R_DARK", "R_MASK")}
    print(DET, refs)
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files]).astype(float)
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
    y0, ny = h["SUBSTRT2"] - 1, h["SUBSIZE2"]
    def ref(key, ext="SCI"):
        name = os.path.basename(refs[key].replace("crds://", ""))
        p = REF + name
        if not os.path.exists(p):
            return None
        d = fits.getdata(p, ext)
        d = d if d.ndim == 2 else d[0]
        off = y0 - (fits.getheader(p)["SUBSTRT2"] - 1)
        return d[off:off + ny]
    sb = ref("R_SUPERB"); sat = ref("R_SATURA")
    print("  superbias on disk:", sb is not None, " saturation on disk:", sat is not None)
    if sb is None:
        continue
    med = np.nanmedian(sci, 0)
    tint = 128 * 0.902
    raw_end = sb + med * tint  # DN at the last group, before linearity (rate is linearized; rough upper bound)
    ap = med > 0.02 * np.nanmax(med)
    tot = np.nansum(med[ap])
    for name, thr in (("exoTEDRF 80%", sat_exo), ("CRDS sat ref", sat)):
        if thr is None:
            print(f"  {name}: reference not on disk"); continue
        m = raw_end >= thr
        grow = m.copy()
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                grow |= np.roll(np.roll(m, dy, 0), dx, 1)
        print(f"  {name}: pixels reaching it {m.sum()} (flux share {np.nansum(med[m])/tot*100:.2f} %), with 3x3 neighbours {grow.sum()}"
              f" ({np.nansum(med[grow & ap])/tot*100:.2f} %)")
    print("  raw at last group: max %.0f, 99.9th pct of aperture %.0f; superbias median %.0f" % (np.nanmax(raw_end), np.nanpercentile(raw_end[ap], 99.9), np.nanmedian(sb)))
    print("  rateints SATURATED-flag pixels per int (mean):", ((dq & 2) > 0).sum((1, 2)).mean())
