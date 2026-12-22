"""Harness check of the hxrg arm: on GJ 3470b F322W2 segment 1, run jwst 2.0.1 Detector1 up to superbias (the
production settings: group_scale, dq_init, saturation, superbias), then (a) jwst's RefPixStep and (b) reffix_hxrg
as stage1_hxrg.py calls it (hxrgB and hxrgC). Report how (b) - (a) is structured: the part that is a constant per
integration, group, amplifier and column parity (the reference-row offsets), the part that is a function of row
only (side-column 1/f), and the rest, on the science rows 4-89 of the first 20 integrations.
usage: hxrg_vs_jwst.py
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/dl_hxrg/repo")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts")
from ref_pixels import reffix_hxrg  # noqa: E402
from stage1_hxrg import KW  # noqa: E402

UNCAL = "/scratch/imalsky/parked_uncal/GJ3470b_F322W2/uncal/jw01185016001_04103_00001-seg001_nrcalong_uncal.fits"
NI = 20


def main():
    from jwst import datamodels
    from jwst.dq_init import DQInitStep
    from jwst.group_scale import GroupScaleStep
    from jwst.refpix import RefPixStep
    from jwst.saturation import SaturationStep
    from jwst.superbias import SuperBiasStep

    m = datamodels.RampModel(UNCAL)
    m.data = m.data[:NI].astype(np.float32)
    m.groupdq = m.groupdq[:NI]
    if m.hasattr("zeroframe") and m.zeroframe is not None and m.zeroframe.shape[0] > NI:
        m.zeroframe = m.zeroframe[:NI]
    m.meta.exposure.nints = NI
    m.meta.exposure.integration_end = m.meta.exposure.integration_start + NI - 1
    for step in (GroupScaleStep, DQInitStep, SaturationStep, SuperBiasStep):
        m = step.call(m)
    base = np.array(m.data, dtype=np.float64)
    jw = np.array(RefPixStep.call(m).data, dtype=np.float64)
    print("jwst refpix vs input: median |change| on science rows", np.median(np.abs(jw - base)[:, :, 4:90]))
    ch = np.arange(2048) // 512
    par = np.arange(2048) % 2
    for tag in ("hxrgB", "hxrgC"):
        hx = base.copy()
        for i in range(NI):
            hx[i] = reffix_hxrg(hx[i].copy(), in_place=True, **KW[tag])
        d = (hx - jw)[:, :, 4:90, :]  # (int, group, row, col)
        # constant per int, group, amp, parity
        c = np.zeros_like(d)
        for a in range(4):
            for p in range(2):
                sel = (ch == a) & (par == p)
                c[..., sel] = np.median(d[..., sel], axis=(2, 3), keepdims=True)
        r1 = d - c
        rowpart = np.median(r1, axis=3, keepdims=True)
        r2 = r1 - rowpart
        print(f"{tag}: rms of hxrg - jwst {np.std(d):.3f} DN; after per-(int,group,amp,parity) constants "
              f"{np.std(r1):.3f}; after a per-row term {np.std(r2):.3f}; max |rest| {np.max(np.abs(r2)):.2f}; "
              f"rms of the constants {np.std(c):.3f}, of the row term {np.std(rowpart):.3f}", flush=True)


if __name__ == "__main__":
    main()
