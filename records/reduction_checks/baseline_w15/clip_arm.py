"""Stage 4 of WASP-15b with a chosen binned clip, from the Stage 3 output of one arm of a baseline run.

usage: clip_arm.py RUN_DIR ARM DET SIGMA
Writes RUN_DIR/DET/Stage4_ARMsigSIGMA_R100. The clip has a box of 5 and no unbinned clip.
"""

import pathlib
import re
import sys

from eureka.S4_generate_lightcurves import s4_genLC

run, arm, det, sigma = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
LABEL = f"nirspec_WASP-15_{det}"
name = f"{arm}sig{sigma}"
source = run / "ecf" / det / f"s4_{arm}_R100"
target = run / "ecf" / det / f"s4_{name}_R100"
target.mkdir(parents=True, exist_ok=True)
text = (source / f"S4_{LABEL}.ecf").read_text()
for key, value in {
    "clip_unbinned": "False",
    "clip_binned": "True",
    "sigma": sigma,
    "box_width": "5",
    "outputdir": f"{det}/Stage4_{name}_R100/",
}.items():
    text, n = re.subn(rf"(?m)^{key}\s.*$", f"{key}    {value}", text)
    if n != 1:
        raise SystemExit(f"key {key} found {n} times in {source}")
(target / f"S4_{LABEL}.ecf").write_text(text)
s4_genLC.genlc(LABEL, ecf_path=str(target) + "/")
