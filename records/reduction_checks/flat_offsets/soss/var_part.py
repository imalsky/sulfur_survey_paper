"""Run soss_stage123.py (frozen 860b015) 'part' with step-level stage2_kwargs allowed: its check_signature refuses
any keyword that is not a named run_stage2 parameter, but exoTEDRF passes a step-name key ({'BackgroundStep': {...}})
on to that step. Only that check is relaxed. usage: as 'soss_stage123.py part ...'."""
import sys
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/860b015/code/reduction_pipeline")
import soss_stage123 as M

STEPS = set(M.STAGE1_STEPS) | set(M.STAGE2_STEPS)
_check = M.check_signature


def check_signature(fn, kwargs):
    _check(fn, {k: v for k, v in kwargs.items() if k not in STEPS})


if __name__ == "__main__":
    M.check_signature = check_signature
    sys.argv = [M.__file__] + sys.argv[1:]
    M.main()
