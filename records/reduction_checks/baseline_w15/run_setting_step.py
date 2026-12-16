"""Run one stage of the WASP-15b baseline with some settings changed: one step away from the published recipe.

usage: run_setting_step.py RUN_DIR DET STAGE ARM GRID KEY=VALUE [KEY=VALUE ...]
The arguments before the settings are those of run_baseline.py, which does the work. Each KEY must be in the
published control file of that stage; its value is replaced and the change is printed.
"""

import sys

import run_baseline


def main() -> None:
    """Check that each changed key is in the published control file, then run the stage through run_baseline."""
    stage = int(sys.argv[3])
    changes = dict(setting.split("=", 1) for setting in sys.argv[6:])
    source = (run_baseline.CONTROL / f"S{stage}_nirspec_WASP-15_{sys.argv[2]}.ecf").read_text().splitlines()
    present = {line.split("#", 1)[0].split()[0] for line in source if line.split("#", 1)[0].split()}
    missing = sorted(set(changes) - present)
    if missing:
        raise SystemExit(f"not in the published Stage {stage} file: {missing}")
    run_baseline.PUBLISHED_PRODUCT.setdefault(stage, {}).update(changes)
    sys.argv = sys.argv[:6]
    run_baseline.main()


# Stage 1 starts worker processes that import this file again: without the guard each would start the stage itself.
if __name__ == "__main__":
    main()
