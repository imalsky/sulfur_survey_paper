"""Stage 1 (per segment) and Stage 2 (merged) with jwst 1.12.2 and the Eureka! commit that pins it.

usage: s12.py DET 1 SEG        Stage 1 of one uncal segment
       s12.py DET 2            Stage 2 of all segments of DET (their Stage 1 outputs are linked into one folder)
Settings are those of the original run (driver_original/templates/S1.ecf, S2.ecf) mapped to this Eureka! commit;
bg_method (absent in this commit) and the ramp-fit/jump worker count ('none': the ramp-fit option accepts only
none/quarter/half/all, and half or all would count all CPUs of the machine) are the departures.
"""

import glob
import os
import sys
from pathlib import Path

T4 = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks/test4")
TOP = T4 / "HAT-P-30b"
IGNORE_LOW = {"nrs1": "600", "nrs2": "None"}

S1 = """suffix {det}_uncal
maximum_cores 'none'
ramp_fit_algorithm 'default'
skip_group_scale False
skip_dq_init False
skip_saturation False
skip_ipc True
skip_superbias False
skip_refpix False
skip_linearity False
skip_persistence True
skip_dark_current False
skip_jump False
skip_ramp_fitting False
skip_gain_scale False
jump_rejection_threshold 10.0
custom_linearity False
linearity_file /path/to/custom/linearity/fits/file
bias_correction smooth
bias_group 1
bias_smooth_length 30
custom_bias False
superbias_file /path/to/custom/superbias/fits/file
update_sat_flags False
expand_prev_group False
dq_sat_mode percentile
dq_sat_percentile 50
dq_sat_columns [[0, 0], [0,0], [0,0], [0,0], [0,0]]
grouplevel_bg True
ncpu 1
bg_y1 6
bg_y2 26
bg_deg 0
p3thresh 3
verbose True
isplots_S1 1
nplots 5
hide_plots True
bg_disp False
bg_x1 None
bg_x2 None
masktrace True
window_len 11
expand_mask 10
ignore_low {ignore_low}
ignore_hi None
refpix_corr False
npix_top 8
npix_bot 8
topdir {top}/
inputdir {inputdir}
outputdir {outputdir}
testing_S1 False
default_ramp_fit_weighting default
default_ramp_fit_fixed_exponent 10
default_ramp_fit_custom_snr_bounds [5,10,20,50,100]
default_ramp_fit_custom_exponents [0.4,1,3,6,10]
"""

S2 = """suffix {det}_rateints
slit_y_low -1
slit_y_high 50
waverange_start 6e-08
waverange_end 6e-06
skip_bkg_subtract True
skip_imprint_subtract True
skip_msa_flagging True
skip_extract_2d False
skip_srctype False
skip_master_background True
skip_wavecorr True
skip_flat_field True
skip_straylight True
skip_fringe True
skip_pathloss True
skip_barshadow True
skip_photom True
skip_resample True
skip_cube_build True
skip_extract_1d True
testing_S2 False
hide_plots True
topdir {top}/
inputdir {inputdir}
outputdir {outputdir}
"""


def main() -> None:
    """Write the Stage 1 or Stage 2 control file named on the command line and run that stage."""
    det, stage = sys.argv[1], int(sys.argv[2])
    ecfdir = TOP / "ecf" / det
    ecfdir.mkdir(parents=True, exist_ok=True)
    if stage == 1:
        seg = int(sys.argv[3])
        label = f"hatp30b_{det}_s{seg}"
        indir = T4 / f"in_{det}_seg{seg}"
        indir.mkdir(exist_ok=True)
        for f in glob.glob(str(T4 / "uncal_dl" / f"*seg00{seg}_{det}_uncal.fits")):
            (indir / Path(f).name).symlink_to(f)
        text = S1.format(
            det=det,
            top=TOP,
            ignore_low=IGNORE_LOW[det],
            inputdir=os.path.relpath(indir, TOP) + "/",
            outputdir=f"{det}/Stage1_seg{seg}/",
        )
        (ecfdir / f"S1_{label}.ecf").write_text(text)
        from eureka.S1_detector_processing.s1_process import rampfitJWST

        rampfitJWST(label, ecf_path=str(ecfdir) + "/")
    else:
        label = f"hatp30b_{det}"
        merged = TOP / det / "Stage1" / "S1_merged"
        merged.mkdir(parents=True, exist_ok=True)
        files = sorted(glob.glob(str(TOP / det / "Stage1_seg*" / "S1_*" / f"*{det}_rateints.fits")))
        if len(files) != 3:
            raise FileNotFoundError(f"expected 3 rateints files for {det}, found {files}")
        for f in files:
            (merged / Path(f).name).symlink_to(f)
        text = S2.format(det=det, top=TOP, inputdir=f"{det}/Stage1/S1_merged/", outputdir=f"{det}/Stage2/")
        (ecfdir / f"S2_{label}.ecf").write_text(text)
        from eureka.S2_calibrations.s2_calibrate import calibrateJWST

        calibrateJWST(label, ecf_path=str(ecfdir) + "/")
    print("S12_DONE", det, stage, flush=True)


if __name__ == "__main__":
    main()
