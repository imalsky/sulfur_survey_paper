"""run_case2.py with the 1000-bar configs of WASP-39b and TrES-4b added (run_case2.py was in use when they were made).

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/round2/run_extra1000.py {w39b,tres4b} 1000 --cases ...
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import run_case2  # noqa: E402

run_case2.PLANETS["w39b"][1][1000] = run_case2.R2 / "configs/W39b_survey_cap10k_1000bar.yaml"
run_case2.PLANETS["tres4b"][1][1000] = run_case2.R2 / "configs/tres4b_survey_1000bar.yaml"

if __name__ == "__main__":
    sys.exit(run_case2.main())
