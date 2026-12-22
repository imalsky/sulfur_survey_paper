"""HD 189733b F322W2 run of scratch/nircam_miri_diffs/item1/process_seg.py (Stage 1 arms A, A0, B1 SPARTA one-pass
ramp fit, B2 SPARTA two-pass fit as in Zhang et al. 2025), with the F322W2 extraction: columns 15-1708, box half-width
9, our background beyond 14 rows, the zh background's 1/f window columns 1894-2043 (SPARTA constants.py F322W2).

usage: process_seg322.py SEGFILE OUTDIR --trace TRACE.npy
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1")
import process_seg as ps  # noqa: E402

ps.X0, ps.X1, ps.HW, ps.BG_HW = 15, 1709, 9, 14
ps.ECF = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/ecf/nrcalong/s1/"
          "S1_hd189733b_f322w2_nrcalong.ecf")


def bg_zh(img):
    """Zhang et al. 2025 / SPARTA for F322W2: row median of columns 1894-2043, then column median of rows 4-10, 57-63."""
    out = img - np.nanmedian(img[:, :, 1894:2044], axis=2)[:, :, None]
    rows = np.r_[4:11, 57:64]
    return out - np.nanmedian(out[:, rows, :], axis=1)[:, None, :]


ps.bg_zh = bg_zh

if __name__ == "__main__":
    ps.main()
