"""Step 2c: what is in the raw ramps of integration 443 (segment 3, integration 101 of 168). Group-to-group
differences on the order-1 trace region against the neighbouring integrations, and the raw DQ (GROUPDQ, PIXELDQ)
of the uncal file. Writes logs/s4_raw443.log."""

import numpy as np
from astropy.io import fits

import fitlib as F

HERE = F.Path(__file__).resolve().parent
UNCAL = f"{F.TOP}/uncal/jw01201008001_04101_00001-seg003_nis_uncal.fits"
K = 443 - 342
lines = []
with fits.open(UNCAL, memmap=True, do_not_scale_image_data=True) as h:
    lines.append("extensions: " + ", ".join(f"{x.name}{x.shape if hasattr(x, 'shape') else ''}" for x in h))
    sci = h["SCI"].data
    bzero = h["SCI"].header.get("BZERO", 0)
    hdr = h[0].header
    lines.append(
        f"NGROUPS {hdr.get('NGROUPS')} NINTS {hdr.get('NINTS')} INTSTART {hdr.get('INTSTART')} "
        f"INTEND {hdr.get('INTEND')} TFRAME {hdr.get('TFRAME')}"
    )
    for k in range(K - 2, K + 3):
        r = np.asarray(sci[k], dtype=np.float64) + bzero  # (ngroups, 256, 2048)
        d = np.diff(r, axis=0)
        med = [float(np.median(x)) for x in d]
        p99 = [float(np.percentile(x, 99.9)) for x in d]
        zero = [int(np.sum(g == 0)) for g in r]
        lines.append(
            f"int {342 + k}: median group step {np.round(med, 1).tolist()}  99.9th pct {np.round(p99, 0).tolist()}"
            f"  zero pixels per group {zero}  group means {np.round(r.mean(axis=(1, 2)), 1).tolist()}"
        )
    if "INT_TIMES" in h:
        t = h["INT_TIMES"].data
        lines.append(
            f"INT_TIMES row {K}: {t[K]}; neighbours mid-time steps (s) "
            f"{np.round(np.diff(t['int_mid_BJD_TDB'][K - 2 : K + 3]) * 86400, 2).tolist()}"
        )
(HERE / "logs/s4_raw443.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
