"""Run Eureka! Stage 5 once from a filled original-run ECF, with a different input, output, EPF and channel subset.

usage: s5run.py TOPDIR DET INPUTDIR OUTPUTDIR EPF SKIP SEED [NSTEPS]
TOPDIR/INPUTDIR hold a Stage 4 folder (a symlink to the original is fine); OUTPUTDIR is relative to TOPDIR.
SKIP is a comma list of zero-based channels to skip, "all" (white fit only) or "none".
The ECF is the one used by the original run (HAT-P-30b/ecf/DET/) with only topdir, inputdir, outputdir,
fit_par and skip_channels changed. SEED seeds numpy's global generator (Eureka! draws its walker start
positions from it); emcee's own generator is not seeded.
"""

import re
import shutil
import sys
from pathlib import Path

import numpy as np

ORIG = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/ecf")
NCH = {"nrs1": 30, "nrs2": 31}


def main() -> None:
    """Write the Stage 5 control files named on the command line and run the Eureka! fit."""
    topdir, det, inputdir, outputdir, epf, skip, seed = sys.argv[1:8]
    nsteps = sys.argv[8] if len(sys.argv) > 8 else None
    topdir = Path(topdir)
    label = f"hatp30b_{det}"
    text = (ORIG / det / f"S5_{label}.ecf").read_text()
    sets = {"topdir": str(topdir) + "/", "inputdir": inputdir, "outputdir": outputdir, "fit_par": "./S5_fit_par.epf"}
    if nsteps:
        sets.update(run_nsteps=nsteps, run_nburn=str(int(nsteps) // 3))
    for key, val in sets.items():
        text, n = re.subn(rf"^{key}\s+\S+", f"{key} {val}", text, flags=re.M)
        if n != 1:
            raise ValueError(f"ecf key {key} matched {n} times")
    if skip == "all":
        skip_list = list(range(NCH[det]))
    elif skip == "none":
        skip_list = []
    else:
        skip_list = [int(s) for s in skip.split(",")]
    text += f"\nskip_channels {skip_list}\n"
    ecfdir = topdir / "ecf" / outputdir.strip("/").replace("/", "_")
    ecfdir.mkdir(parents=True, exist_ok=True)
    (ecfdir / f"S5_{label}.ecf").write_text(text)
    shutil.copy(epf, ecfdir / "S5_fit_par.epf")
    (topdir / outputdir).mkdir(parents=True, exist_ok=True)
    np.random.seed(int(seed))
    from eureka.S5_lightcurve_fitting.s5_fit import fitlc

    fitlc(label, ecf_path=str(ecfdir) + "/")
    print("S5RUN_DONE", flush=True)


if __name__ == "__main__":
    main()
