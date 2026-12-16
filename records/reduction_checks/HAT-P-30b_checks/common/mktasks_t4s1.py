"""Queue the Stage 1 tasks of test 4 (one per detector and segment). usage: mktasks_t4s1.py"""

import json
from pathlib import Path

C = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks")
V = "/home/imalsky/VULCAN_Project/.eureka-env-jwst1122/bin/python -I"
ENV = {
    "CRDS_PATH": "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/crds_cache_1253",
    "CRDS_SERVER_URL": "https://jwst-crds.stsci.edu",
    "CRDS_CONTEXT": "jwst_1253.pmap",
}
for det in ("nrs1", "nrs2"):
    for seg in (1, 2, 3):
        smoke = det == "nrs1" and seg == 3
        tid = f"t4-{det}-S1-seg{seg}"
        cmd = f"{V} {C}/test4/scripts/s12.py {det} 1 {seg}"
        (C / "pool" / "queue" / f"{tid}.json").write_text(
            json.dumps({"id": tid, "cmd": cmd, "deps": [], "priority": 5 if smoke else 20, "env": ENV})
        )
