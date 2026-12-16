"""Queue the Stage 5 tasks of one test and detector: one white-light task, then spectroscopic chunks.

usage: mktasks.py TESTDIR TASKPREFIX DET SCATTER(0|1) SEED PRIORITY STAGE4_DIR [NCHUNK] [EPF_ORIG]
Makes TESTDIR/s4_DET -> STAGE4_DIR, then pool/queue/TASKPREFIX-DET-*.json. The white task also writes the
spectroscopic EPF (white-light values fixed). Chunks are fitted in separate processes because
Eureka! fits channels one after another; each channel is an independent fit.
"""

import json
import sys
from pathlib import Path

import numpy as np

COMMON = Path(__file__).resolve().parent
POOL = COMMON.parent / "pool"
PY = "/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I"
ORIG_EPF = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/ecf/{det}/S5_fit_par.epf"
NCH = {"nrs1": 30, "nrs2": 31}


def main() -> None:
    """Write the white-light and chunk task files for the test and detector named on the command line."""
    testdir, prefix, det, scatter, seed, prio, s4 = sys.argv[1:8]
    nchunk = int(sys.argv[8]) if len(sys.argv) > 8 else 6
    epf_orig = sys.argv[9] if len(sys.argv) > 9 else ORIG_EPF.format(det=det)
    testdir = Path(testdir)
    testdir.mkdir(parents=True, exist_ok=True)
    link = testdir / f"s4_{det}"
    if link.is_symlink():
        link.unlink()
    link.symlink_to(s4)
    (testdir / "epf").mkdir(exist_ok=True)
    epf_w, epf_s = testdir / "epf" / f"{det}_white.epf", testdir / "epf" / f"{det}_spec.epf"
    run = f"{PY} {COMMON}/s5run.py {testdir} {det} s4_{det}/"
    white_csv = f"{testdir}/{det}/white/S5_*/ap4_bg*/S5_emcee_fitparams_white.csv"
    wcmd = (
        f"{PY} {COMMON}/mkepf.py white {epf_orig} {epf_w} {scatter} && "
        f"{run} {det}/white/ {epf_w} all {seed} && "
        f"{PY} {COMMON}/mkepf.py spec {epf_orig} {epf_s} {scatter} $(ls {white_csv})"
    )
    tasks = [{"id": f"{prefix}-{det}-W", "cmd": wcmd, "deps": [], "priority": prio}]
    for j, chans in enumerate(np.array_split(np.arange(NCH[det]), nchunk)):
        keep = set(chans.tolist())
        skip = ",".join(str(c) for c in range(NCH[det]) if c not in keep)
        cmd = f"{run} {det}/chunk{j}/ {epf_s} {skip} {int(seed) * 100 + j + 1}"
        tasks.append({"id": f"{prefix}-{det}-C{j}", "cmd": cmd, "deps": [f"{prefix}-{det}-W"], "priority": prio})
    for t in tasks:
        t["priority"] = int(t["priority"])
        (POOL / "queue" / f"{t['id']}.json").write_text(json.dumps(t))
    print("queued", [t["id"] for t in tasks])


if __name__ == "__main__":
    main()
