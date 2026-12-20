"""Aperture sums of the NRS1 ramps, group by group, before ramp fitting (jwst 2.0.1, CRDS context of the env).

usage: ramp_sums.py UNCAL_DIR OUT_NPZ
Each uncal file runs dq_init, saturation, superbias (CRDS, unscaled), refpix and linearity; the aperture is trace
row +-4 over columns 600-2039 (trace from the median last-minus-first-group image). Pixels flagged DO_NOT_USE, or
saturated in any group of any integration, are left out of every integration. Saved: S_lin[int, group] (after
linearity) and S_raw[int, group] (before linearity, superbias and refpix applied), the BMJD_TDB mid times and the
number of aperture pixels.
"""

import glob
import sys

import numpy as np
from jwst.dq_init import DQInitStep
from jwst.linearity import LinearityStep
from jwst.refpix import RefPixStep
from jwst.saturation import SaturationStep
from jwst.superbias import SuperBiasStep
from stdatamodels.jwst import datamodels

X0, X1, HW = 600, 2040, 4
SAT, DNU = 2, 1


def main():
    files = sorted(glob.glob(f"{sys.argv[1]}/*nrs1_uncal.fits"))
    models_raw, models_lin, times = [], [], []
    for f in files:
        m = datamodels.RampModel(f)
        m = DQInitStep.call(m)
        m = SaturationStep.call(m)
        m = SuperBiasStep.call(m)
        m = RefPixStep.call(m)
        raw = m.data.copy()
        m = LinearityStep.call(m)
        models_raw.append((raw, m.groupdq.copy(), m.pixeldq.copy()))
        models_lin.append(m.data.copy())
        times.append(np.asarray(m.int_times["int_mid_BJD_TDB"]))
        print(f, m.data.shape, flush=True)
    raw = np.concatenate([r[0] for r in models_raw])
    lin = np.concatenate(models_lin)
    gdq = np.concatenate([r[1] for r in models_raw])
    pdq = models_raw[0][2] | models_raw[1][2]
    img = np.nanmedian(lin[:, -1] - lin[:, 0], axis=0)
    trace = np.argmax(np.nan_to_num(img[:, X0:X1]), axis=0)
    rows = np.arange(img.shape[0])[:, None]
    ap = np.zeros(img.shape, bool)
    ap[:, X0:X1] = np.abs(rows - trace[None, :]) <= HW
    bad = ((pdq & DNU) > 0) | ((gdq & SAT) > 0).any(axis=(0, 1)) | np.logical_not(np.isfinite(lin).all(axis=(0, 1)))
    use = ap & np.logical_not(bad)
    s_lin = lin[:, :, use].sum(axis=2, dtype=np.float64)
    s_raw = raw[:, :, use].sum(axis=2, dtype=np.float64)
    peak = np.median(lin[:, -1] - lin[:, 0], axis=0)[use]
    np.savez(
        sys.argv[2], S_lin=s_lin, S_raw=s_raw, time=np.concatenate(times), npix=use.sum(), n_ap=ap.sum(), peak_dn=peak
    )
    print("aperture pixels", ap.sum(), "used", use.sum(), "saturated or bad", (ap & bad).sum())


if __name__ == "__main__":
    main()
