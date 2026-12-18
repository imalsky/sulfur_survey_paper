"""Eureka! Stage 1 on one segment with a given maximum_cores; dumps the jump step's input and output.

usage: run_s1.py SRC_ECF WORKDIR LABEL MAXCORES NCPU DUMP_PREFIX
The ECF is copied with topdir, maximum_cores and ncpu replaced; the jump step's JumpData (deep copy, before the
call) is pickled to DUMP_PREFIX_jumpdata.pkl and its returned gdq saved to DUMP_PREFIX_gdq.npy (one segment only).
The stcal pool uses the spawn context, so everything runs under the main guard.
"""

import copy
import pickle
import re
import sys
from pathlib import Path

import numpy as np


def main():
    """Copy the control file, run Stage 1 with the jump step wrapped, and save its input and flags."""
    src, work, label, maxcores, ncpu, dump = sys.argv[1:7]
    work = Path(work)
    ecfdir = work / f"ecf_mc{maxcores}"
    ecfdir.mkdir(parents=True, exist_ok=True)
    text = Path(src).read_text()
    text = re.sub(r"(?m)^maximum_cores\s+.*$", f"maximum_cores       '{maxcores}'", text)
    text = re.sub(r"(?m)^ncpu\s+.*$", f"ncpu                {ncpu}", text)
    text = re.sub(r"(?m)^topdir\s+.*$", f"topdir              {work}/", text)
    text = re.sub(r"(?m)^outputdir\s+.*$", f"outputdir           out_mc{maxcores}/", text)
    (ecfdir / f"S1_{label}.ecf").write_text(text)

    import jwst.jump.jump_step as js

    orig = js.detect_jumps_data

    def wrapped(jump_data):
        if maxcores == "1":  # the replay input; the other run keeps only its output gdq
            with open(f"{dump}_jumpdata.pkl", "wb") as f:
                pickle.dump(copy.deepcopy(jump_data), f, protocol=4)
        out = orig(jump_data)
        np.save(f"{dump}_gdq.npy", out[0])
        print(f"JUMPDUMP n_crs={out[2]} n_ext={out[3]}", flush=True)
        return out

    js.detect_jumps_data = wrapped

    from eureka.S1_detector_processing import s1_process

    s1_process.rampfitJWST(label, ecf_path=str(ecfdir) + "/")


if __name__ == "__main__":
    main()
