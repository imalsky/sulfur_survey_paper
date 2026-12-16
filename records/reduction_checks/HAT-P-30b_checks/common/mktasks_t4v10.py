"""Queue Stages 1-4 of test 4, second attempt (jwst 1.12.2 with Eureka! v1.0 for Stages 1-2; Eureka! 1.4 for Stages 3-4).
usage: mktasks_t4v10.py
"""

import json
from pathlib import Path

C = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks")
V = "/home/imalsky/VULCAN_Project/.eureka-env-jwst1122-v10/bin/python -I"
E = "/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I"
CRDS = {
    "CRDS_PATH": "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/crds_cache_1253",
    "CRDS_SERVER_URL": "https://jwst-crds.stsci.edu",
    "CRDS_CONTEXT": "jwst_1253.pmap",
}
PRIO = 12
for det in ("nrs1", "nrs2"):
    tasks = [
        {
            "id": f"t4v10-{det}-S1-seg{s}",
            "cmd": f"{V} {C}/test4/scripts/s12b.py {det} 1 {s}",
            "deps": [],
            "priority": PRIO,
            "env": CRDS,
        }
        for s in (1, 2, 3)
    ]
    tasks += [
        {
            "id": f"t4v10-{det}-S2",
            "cmd": f"{V} {C}/test4/scripts/s12b.py {det} 2",
            "deps": [f"t4v10-{det}-S1-seg{s}" for s in (1, 2, 3)],
            "priority": PRIO,
            "env": CRDS,
        },
        {
            "id": f"t4v10-{det}-S34",
            "cmd": f"{E} {C}/test4/v10/driver/reduce.py HAT-P-30b {det} --stages 3 4",
            "deps": [f"t4v10-{det}-S2"],
            "priority": PRIO,
            "env": {**CRDS, "OMP_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"},
        },
    ]
    for t in tasks:
        (C / "pool" / "queue" / f"{t['id']}.json").write_text(json.dumps(t))
