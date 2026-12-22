"""Write runs/<name>/config.json (daw paths) from the run's own record, so nautilus_report.config_from_json reads it.

    python prepare.py NAME [NAME ...]

Runs of before the mass was sampled and the C/O prior was uniform lack four keys; they are added at the values those
runs used, and their vulcan3 config is the run's own copy.
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OLD = {"infer_lnM": False, "c_o_prior_shape": "linear"}
for name in sys.argv[1:]:
    run = HERE / "runs" / name
    d = json.loads((run / "config.nas.json").read_text())
    d["out_dir"] = str(run)
    d["obs_dir"] = str(REPO / d["obs_dir"].split("/vulcan-retrieval/")[1])
    d.update({k: v for k, v in OLD.items() if k not in d})
    case = REPO / d["vulcan_cfg_name"]
    if case.read_bytes() != (run / "vulcan_cfg.yaml").read_bytes():
        d["vulcan_cfg_name"] = str(run / "vulcan_cfg.yaml")
        print(name, "uses its own vulcan3 config copy")
    (run / "config.json").write_text(json.dumps(d, indent=1))
