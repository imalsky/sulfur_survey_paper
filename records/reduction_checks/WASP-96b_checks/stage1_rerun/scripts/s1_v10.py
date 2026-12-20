"""Eureka! v1.0 Stage 1 under the environment with jwst 1.12.2 / stcal 1.4.4 (the version test).

usage: s1_v10.py ECF_DIR LABEL
The Eureka! v1.0 source cloned into this topic folder is put first on sys.path; the control file is the baseline's
rendered S1 file with maximum_cores 'none' (jwst 1.12.2 takes none/quarter/half/all only) and its own topdir.
"""

import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/eureka_v1.0/src")
import eureka  # noqa: E402
import jwst  # noqa: E402
import stcal  # noqa: E402

print("eureka", eureka.__file__, eureka.__version__, "jwst", jwst.__version__, "stcal", stcal.__version__, flush=True)
from eureka.S1_detector_processing import s1_process  # noqa: E402

if __name__ == "__main__":
    s1_process.rampfitJWST(sys.argv[2], ecf_path=sys.argv[1] + "/")
