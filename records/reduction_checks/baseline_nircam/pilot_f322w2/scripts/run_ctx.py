"""Run one stage of the record arm under an older CRDS context: run_ctx.py PILOT_DIR ARM STAGE (ARM is ctx<NNNN>).

The arm is the record arm of run_stage.py with nothing changed in the control files; the context is set by the
caller (stage_ctx.sh exports CRDS_CONTEXT=jwst_<NNNN>.pmap). Added here so run_stage.py is not edited while other
units run it.
"""

import sys

import run_stage

if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    run_stage.ARMS[sys.argv[2]] = {}
    run_stage.main()
