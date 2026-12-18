"""Run Eureka! 1.4 Stage 1 as released, but also save the jump step's output ramp (GROUPDQ per group).

usage: s1_savejump.py ECF_DIR
"""

import sys

from eureka.S1_detector_processing import s1_process

ecf_dir = sys.argv[1]
_orig_run = s1_process.EurekaS1Pipeline.run


def run(self, *args, **kwargs):
    """Eureka! Stage 1 run with the jump step saving its output."""
    self.jump.save_results = True
    self.jump.output_dir = self.output_dir
    return _orig_run(self, *args, **kwargs)


s1_process.EurekaS1Pipeline.run = run
s1_process.rampfitJWST("proof_nrs1", ecf_path=ecf_dir)
