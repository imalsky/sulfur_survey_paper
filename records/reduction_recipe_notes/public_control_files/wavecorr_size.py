"""Measure what the jwst wavecorr step does to the wavelengths of a NIRSpec bright-object time series.

Runs assign_wcs, extract_2d and srctype on one rateints file, then wavecorr, and prints the change in the
wavelength map. Usage: wavecorr_size.py <rateints.fits> [...]
"""

import sys

import numpy as np
from jwst.assign_wcs import AssignWcsStep
from jwst.extract_2d import Extract2dStep
from jwst.srctype import SourceTypeStep
from jwst.wavecorr import WavecorrStep

for path in sys.argv[1:]:
    model = SourceTypeStep.call(Extract2dStep.call(AssignWcsStep.call(path)))
    before = np.array(model.wavelength, dtype=np.float64)
    after_model = WavecorrStep.call(model)
    after = np.array(after_model.wavelength, dtype=np.float64)
    ok = np.isfinite(before) & np.isfinite(after)
    shift_nm = (after - before)[ok] * 1e3
    dispersion_nm = np.nanmedian(np.abs(np.diff(before, axis=1))) * 1e3
    print(path.rsplit("/", 1)[-1])
    print(
        "  exp_type",
        model.meta.exposure.type,
        "| source type",
        model.source_type,
        "| source_xpos",
        model.source_xpos,
        "| wavecorr status",
        after_model.meta.cal_step.wavecorr,
    )
    print(
        f"  wavelength shift, nm: median {np.median(shift_nm):+.4f}, "
        f"min {shift_nm.min():+.4f}, max {shift_nm.max():+.4f}"
    )
    print(
        f"  dispersion {dispersion_nm:.4f} nm per pixel, "
        f"so the median shift is {np.median(shift_nm) / dispersion_nm:+.4f} pixel"
    )
    wave = before[ok]
    for lo, hi in ((2.8, 3.0), (3.6, 3.8), (3.9, 4.1), (5.0, 5.2)):
        sel = (wave > lo) & (wave < hi)
        if sel.any():
            print(f"    {lo}-{hi} um: {np.median(shift_nm[sel]):+.4f} nm")
