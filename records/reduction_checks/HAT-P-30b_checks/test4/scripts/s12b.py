"""Stage 1 (per segment) and Stage 2 (merged) with jwst 1.12.2 and Eureka! v1.0, from the original run's ECFs.

usage: s12b.py DET 1 SEG | s12b.py DET 2
The ECFs are the original run's (HAT-P-30b/ecf/DET/S1_*.ecf, S2_*.ecf) with only topdir, inputdir, outputdir,
maximum_cores ('none': the ramp-fit option takes only none/quarter/half/all, and half or all would count all CPUs of the
machine) and ncpu (1) changed. Keys that v1.0 does not read are ignored by Eureka!.
"""

import glob
import os
import re
import sys
from pathlib import Path

ORIG = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/ecf")
T4 = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks/test4/v10")
TOP = T4 / "HAT-P-30b"


def fill(text: str, **kv: str) -> str:
    """Set each given key of an ECF text to its value, requiring exactly one matching line per key."""
    for key, val in kv.items():
        text, n = re.subn(rf"^{key}\s+\S+", f"{key} {val}", text, flags=re.M)
        if n != 1:
            raise ValueError(f"ecf key {key} matched {n} times")
    return text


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
        text = fill(
            (ORIG / det / f"S1_hatp30b_{det}.ecf").read_text(),
            topdir=f"{TOP}/",
            inputdir=os.path.relpath(indir, TOP) + "/",
            outputdir=f"{det}/Stage1_seg{seg}/",
            maximum_cores="'none'",
            ncpu="1",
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
        text = fill(
            (ORIG / det / f"S2_hatp30b_{det}.ecf").read_text(),
            topdir=f"{TOP}/",
            inputdir=f"{det}/Stage1/S1_merged/",
            outputdir=f"{det}/Stage2/",
        )
        (ecfdir / f"S2_{label}.ecf").write_text(text)
        from eureka.S2_calibrations.s2_calibrate import calibrateJWST

        calibrateJWST(label, ecf_path=str(ecfdir) + "/")
    print("S12_DONE", det, stage, flush=True)


if __name__ == "__main__":
    main()
