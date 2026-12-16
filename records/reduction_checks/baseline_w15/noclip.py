"""NRS2 of WASP-15b, Stages 4 and 5 as in the shipped arm of rung 0, but with `clip_unbinned False`.

usage: noclip.py RUN_DIR
The published NRS2 light curves match our Stage 3 spectra only without the unbinned clip that the record's Stage 4
file switches on. This arm measures what that one key does to the spectrum.
"""

import os
import pathlib
import re
import sys

from eureka.S4_generate_lightcurves import s4_genLC
from eureka.S5_lightcurve_fitting import s5_fit

run = pathlib.Path(sys.argv[1])
LABEL = "nirspec_WASP-15_nrs2"
ncpu = len(os.sched_getaffinity(0))


def copy_with(stage: int, changes: dict[str, str]) -> str:
    """Copy the shipped control files of a stage with the given keys changed; return the new folder."""
    source = run / "ecf" / "nrs2" / f"s{stage}_shipped_R100"
    target = run / "ecf" / "nrs2" / f"s{stage}_noclip_R100"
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


s4_genLC.genlc(LABEL, ecf_path=copy_with(4, {"clip_unbinned": "False", "outputdir": "nrs2/Stage4_noclip_R100/"}))
newest = sorted((run / "nrs2" / "Stage4_noclip_R100").glob("S4_*"), key=lambda p: p.stat().st_mtime)[-1]
s5_fit.fitlc(
    LABEL,
    ecf_path=copy_with(
        5, {"inputdir": str(newest.relative_to(run)) + "/", "outputdir": "nrs2/Stage5_noclip_R100/", "ncpu": str(ncpu)}
    ),
)
