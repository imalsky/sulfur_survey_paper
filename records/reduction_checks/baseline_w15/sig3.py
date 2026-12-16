"""WASP-15b, Stages 4 and 5 with the binned clip that reproduces the published masks.

The clip is 3 sigma with a box of 5, and there is no unbinned clip.

usage: sig3.py RUN_DIR {4|5} DET
The record's Stage 4 files say 5 sigma (and an unbinned clip with a box of 20 on NRS2); the published light curves
mask the points that a 3 sigma binned clip with a box of 5 masks, on both detectors.
"""

import os
import pathlib
import re
import sys

run, stage, det = pathlib.Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
LABEL = f"nirspec_WASP-15_{det}"


def copy_with(changes: dict[str, str]) -> str:
    """Copy the shipped control files of the stage with the given keys changed; return the new folder."""
    source = run / "ecf" / det / f"s{stage}_shipped_R100"
    target = run / "ecf" / det / f"s{stage}_sig3_R100"
    target.mkdir(parents=True, exist_ok=True)
    text = (source / f"S{stage}_{LABEL}.ecf").read_text()
    for key, value in changes.items():
        text, n = re.subn(rf"(?m)^{key}\s.*$", f"{key}    {value}", text)
        if n != 1:
            raise SystemExit(f"S{stage}: key {key} found {n} times in {source}")
    (target / f"S{stage}_{LABEL}.ecf").write_text(text)
    for epf in source.glob("*.epf"):
        (target / epf.name).write_text(epf.read_text())
    return str(target) + "/"


if stage == 4:
    from eureka.S4_generate_lightcurves import s4_genLC

    s4_genLC.genlc(
        LABEL,
        ecf_path=copy_with(
            {
                "clip_unbinned": "False",
                "clip_binned": "True",
                "sigma": "3",
                "box_width": "5",
                "outputdir": f"{det}/Stage4_sig3_R100/",
            }
        ),
    )
else:
    from eureka.S5_lightcurve_fitting import s5_fit

    newest = sorted((run / det / "Stage4_sig3_R100").glob("S4_*"), key=lambda p: p.stat().st_mtime)[-1]
    s5_fit.fitlc(
        LABEL,
        ecf_path=copy_with(
            {
                "inputdir": str(newest.relative_to(run)) + "/",
                "outputdir": f"{det}/Stage5_sig3_R100/",
                "ncpu": str(len(os.sched_getaffinity(0))),
            }
        ),
    )
