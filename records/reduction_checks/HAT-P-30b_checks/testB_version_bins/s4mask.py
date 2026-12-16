"""Rerun Stage 4 on a Stage 3 output with extra detector columns masked.

usage: s4mask.py RUNTOP DET OUTTOP COLUMN[,COLUMN...]
RUNTOP is a run's target folder (holding ecf/DET/S4_*.ecf and DET/Stage3/); OUTTOP gets DET/Stage4/ and a link to the
Stage 3 folder. The ECF is the run's own with topdir, inputdir, outputdir changed and mask_columns added.
"""

import glob
import re
import sys
from pathlib import Path


def main() -> None:
    """Write the Stage 4 control file with the extra masked columns and run Stage 4."""
    runtop, det, outtop, cols = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4]
    label = f"hatp30b_{det}"
    s3 = Path(glob.glob(str(runtop / det / "Stage3" / "S3_*"))[0])
    (outtop / det).mkdir(parents=True, exist_ok=True)
    link = outtop / det / "Stage3_link"
    if not link.exists():
        link.symlink_to(s3)
    text = (runtop / "ecf" / det / f"S4_{label}.ecf").read_text()
    for key, val in {"topdir": f"{outtop}/", "inputdir": f"{det}/Stage3_link/", "outputdir": f"{det}/Stage4/"}.items():
        text, n = re.subn(rf"^{key}\s+\S+", f"{key} {val}", text, flags=re.M)
        if n != 1:
            raise ValueError(f"ecf key {key} matched {n} times")
    text += f"\nmask_columns [{cols}]\n"
    ecfdir = outtop / "ecf" / det
    ecfdir.mkdir(parents=True, exist_ok=True)
    (ecfdir / f"S4_{label}.ecf").write_text(text)
    from eureka.S4_generate_lightcurves.s4_genLC import genlc

    genlc(label, ecf_path=str(ecfdir) + "/")
    print("S4MASK_DONE", flush=True)


if __name__ == "__main__":
    main()
