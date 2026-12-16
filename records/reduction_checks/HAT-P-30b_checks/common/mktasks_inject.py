"""Queue the Stage 5 chunks for synthetic (injected) light curves; the synthetic Stage 4 folders must exist.

usage: mktasks_inject.py TESTDIR DET REALISATION PRIORITY [NCHUNK]
Fits TESTDIR/syn_DET_rN/ with the spectroscopic EPF of the original run: t0, inc, a fixed at the original
white-light fit (the injected values) and a free scatter_mult. No white-light fit is run.
"""

import json
import sys
from pathlib import Path

import numpy as np

COMMON = Path(__file__).resolve().parent
POOL = COMMON.parent / "pool"
PY = "/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I"
ORIG = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b"
NCH = {"nrs1": 30, "nrs2": 31}
APERTURE_DIR = {"nrs1": "ap4_bg8", "nrs2": "ap4_bg10"}


def main() -> None:
    """Write the chunk task files for one injected realisation named on the command line."""
    testdir, det, rea, prio = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    nchunk = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    epf = testdir / "epf" / f"{det}_spec.epf"
    (testdir / "epf").mkdir(exist_ok=True)
    import glob

    white = glob.glob(f"{ORIG}/{det}/Stage5/S5_*/{APERTURE_DIR[det]}/S5_emcee_fitparams_white.csv")[0]
    import subprocess

    subprocess.run(
        PY.split() + [str(COMMON / "mkepf.py"), "spec", f"{ORIG}/ecf/{det}/S5_fit_par.epf", str(epf), "1", white],
        check=True,
    )
    for j, chans in enumerate(np.array_split(np.arange(NCH[det]), nchunk)):
        keep = set(chans.tolist())
        skip = ",".join(str(c) for c in range(NCH[det]) if c not in keep)
        cmd = (
            f"{PY} {COMMON}/s5run.py {testdir} {det} syn_{det}_r{rea}/ r{rea}/{det}/chunk{j}/ {epf} {skip} "
            f"{rea * 1000 + j + 1}"
        )
        tid = f"t3-{det}-r{rea}-C{j}"
        (POOL / "queue" / f"{tid}.json").write_text(json.dumps({"id": tid, "cmd": cmd, "deps": [], "priority": prio}))
    print("queued", det, rea)


if __name__ == "__main__":
    main()
