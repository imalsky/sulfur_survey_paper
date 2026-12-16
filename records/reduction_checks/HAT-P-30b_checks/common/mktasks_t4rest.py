"""Queue Stage 2 (jwst 1.12.2 env) and Stages 3-4 (Eureka! 1.4 env, driver copy in test4/driver) of test 4.

usage: mktasks_t4rest.py
"""

import json
from pathlib import Path

C = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks")
V = "/home/imalsky/VULCAN_Project/.eureka-env-jwst1122/bin/python -I"
E = "/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I"
CRDS = {
    "CRDS_PATH": "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/crds_cache_1253",
    "CRDS_SERVER_URL": "https://jwst-crds.stsci.edu",
    "CRDS_CONTEXT": "jwst_1253.pmap",
}
for det in ("nrs1", "nrs2"):
    tasks = [
        {
            "id": f"t4-{det}-S2",
            "cmd": f"{V} {C}/test4/scripts/s12.py {det} 2",
            "cpus": 1,
            "deps": [f"t4-{det}-S1-seg{s}" for s in (1, 2, 3)],
            "priority": 20,
            "env": CRDS,
        },
        {
            "id": f"t4-{det}-S34",
            "cmd": f"{E} {C}/test4/driver/reduce.py HAT-P-30b {det} --stages 3 4",
            "cpus": 2,
            "deps": [f"t4-{det}-S2"],
            "priority": 20,
            "env": {**CRDS, "OMP_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"},
        },
    ]
    for t in tasks:
        (C / "pool" / "queue" / f"{t['id']}.json").write_text(json.dumps(t))
