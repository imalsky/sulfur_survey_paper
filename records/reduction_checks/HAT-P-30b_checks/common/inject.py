"""Build a synthetic Stage 4 folder: the real time grid, errors and masks, with injected depths and real residuals.

usage: inject.py DET SHIFT OUTDIR
SHIFT is an integer (the same shift for every channel) or "indep:SEED" (an independent shift per channel, drawn with
numpy.random.default_rng(SEED) between 50 and n_integrations - 50; the noise correlation between channels is then lost).
Per channel c: data = F0_c * (baseline_c(t) * transit_c(t; injected depth) + residual_c(t - SHIFT)), where
F0_c is the channel's mean flux, baseline_c and residual_c come from the original run's Stage 5 table for that
channel (best-fit linear baseline; data minus best-fit model), and SHIFT integrations is a cyclic shift, the same for
every channel, so the red noise and its correlation between channels are kept. The transit is batman with the
white-light t0, a/Rs, inc of the original run, ExoTiC-LD quadratic coefficients of the channel, P = 2.8106 d,
e = 0. Injected depth = published depth + 100 ppm sin(2 pi wavelength / 0.4 um). Everything else in the Stage 4
folder (errors, masks, time, limb darkening) is linked or copied unchanged. Writes OUTDIR/inject_truth.json.
"""

import glob
import json
import os
import shutil
import sys
from pathlib import Path

import batman
import h5py
import numpy as np
from astropy.io import ascii as ascii_io

R = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b")
PUB = (
    "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_data/raw/zenodo_23244472/transmission_spectra/"
    "HAT-P-30b_Eureka_R100_{det}.txt"
)
PERIOD_D = 2.8106
SINE_AMPLITUDE = 100e-6  # depth units
SINE_PERIOD_UM = 0.4
TIME_OFFSET_BMJD = 60380.0
APERTURE_DIR = {"nrs1": "ap4_bg8", "nrs2": "ap4_bg10"}  # ap{spec_hw}_bg{bg_hw} of the original run


def main() -> None:
    """Write the synthetic Stage 4 folder and its truth file for the detector, shift and folder on the command line."""
    det, shift_arg, outdir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    ap = APERTURE_DIR[det]
    src = Path(glob.glob(str(R / det / "Stage4" / "S4_*"))[0])
    s5 = Path(glob.glob(str(R / det / "Stage5" / "S5_*" / ap))[0])
    outdir.mkdir(parents=True, exist_ok=True)
    for item in src.iterdir():
        if item.name != ap:
            (outdir / item.name).symlink_to(item)
    (outdir / ap).mkdir(exist_ok=True)
    for item in (src / ap).iterdir():
        if not item.name.endswith("LCData.h5"):
            (outdir / ap / item.name).symlink_to(item)
    h5file = next((src / ap).glob("*LCData.h5"))
    new = outdir / ap / h5file.name
    shutil.copy(h5file, new)
    mid, _, pub, _ = np.loadtxt(PUB.format(det=det), unpack=True)
    white = {}
    for line in open(s5 / "S5_emcee_fitparams_white.csv").read().splitlines()[1:]:
        p = line.split(",")
        white[p[0]] = float(p[5])
    depth_inj = pub + SINE_AMPLITUDE * np.sin(2 * np.pi * mid / SINE_PERIOD_UM)
    with h5py.File(new, "r+") as h:
        data, mask, time = h["data"][:], h["mask"][:], h["time"][:] - TIME_OFFSET_BMJD
        quad = h["exotic-ld_quad"][:]
        if shift_arg.startswith("indep:"):
            shifts = np.random.default_rng(int(shift_arg[6:])).integers(50, len(time) - 50, size=data.shape[0])
        else:
            shifts = np.full(data.shape[0], int(shift_arg))
        if data.shape[0] != len(mid) or not np.allclose(h["wave_mid"][:], mid, atol=1e-4):
            raise ValueError("channel centres differ from the published bins")
        for c in range(data.shape[0]):
            tab = ascii_io.read(glob.glob(str(s5 / f"S5_*Table_Save_ch{c:02d}.txt"))[0])
            if len(tab) != len(time) or not np.allclose(tab["time"], time, atol=1e-6):
                raise ValueError(f"channel {c}: Stage 5 table time axis differs from Stage 4")
            resid = np.nan_to_num(np.asarray(tab["residuals"], dtype=float), nan=0.0)
            p = batman.TransitParams()
            p.t0, p.per, p.rp, p.a, p.inc = white["t0"], PERIOD_D, np.sqrt(depth_inj[c]), white["a"], white["inc"]
            p.ecc, p.w, p.limb_dark, p.u = 0.0, 90.0, "quadratic", list(quad[c])
            transit = batman.TransitModel(p, time).light_curve(p)
            f0 = np.nanmean(np.where(mask[c] == 1, np.nan, data[c]))
            data[c] = f0 * (np.asarray(tab["polynomial"], dtype=float) * transit + np.roll(resid, int(shifts[c])))
        h["data"][...] = data
    truth = {
        "det": det,
        "shift": shift_arg,
        "shifts": [int(x) for x in shifts],
        "depth_injected": depth_inj.tolist(),
        "wave_um": mid.tolist(),
        "white_params_used": white,
        "source_stage4": str(src),
    }
    (outdir / "inject_truth.json").write_text(json.dumps(truth))
    print("wrote", new)


if __name__ == "__main__":
    main()
