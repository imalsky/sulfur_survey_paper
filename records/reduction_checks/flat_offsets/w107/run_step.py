"""Run one driver step of WASP-107b F444W with the production code (frozen 34ffc2e) into this scratch folder.
usage: run_step.py STEP (1|2|3|s4)   env BG_HW (Stage 3 background half-width; default the production 15), NCPU."""
import os
import sys
from pathlib import Path


def main():
    sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/34ffc2e/code/reduction_pipeline")
    import reduce as R
    R.PRODUCTS = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/w107/run")
    _load = R.load_settings

    def load_settings(target, det):
        s = _load(target, det)
        s["ncpu"] = int(os.environ.get("NCPU", "8"))
        if "BG_HW" in os.environ:
            s["bg_hw"] = int(os.environ["BG_HW"])
        return s

    R.load_settings = load_settings
    step = sys.argv[1]
    T, D = "WASP-107b_F444W", "nrcalong"
    print("settings:", {k: load_settings(T, D)[k] for k in ("bg_hw", "spec_hw", "ncpu", "xwindow", "ywindow")}, flush=True)
    if step in ("1", "2", "3"):
        R.run_stage(T, D, int(step))
    else:
        R.run_stage(T, D, 4, "pub")
    print("STEP_DONE", step, flush=True)


if __name__ == "__main__":
    main()
