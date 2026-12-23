"""Print a working directory in which a finished run's own atmosphere and stellar-flux files stand under the paths its vulcan3
config names (the case's files may have been rebuilt since). They come from git, the version whose sha256 the run recorded.

    python scratch/survey_checks/casefiles.py RUN_DIR      from the repo root
"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

run, repo = Path(sys.argv[1]).resolve(), Path.cwd()
case = json.loads((run / "target_manifest.json").read_text())["case_inputs"]
work = repo / "scratch/survey_checks/casefiles" / run.parent.name
for key, ran in case.items():
    if key == "config" or not ran:
        continue
    path = ran["path"].split("/vulcan-retrieval/", 1)[-1]
    revs = subprocess.run(["git", "log", "--format=%H", "--", path], capture_output=True, text=True, check=True).stdout.split()
    for rev in revs:
        blob = subprocess.run(["git", "show", f"{rev}:{path}"], capture_output=True, check=True).stdout
        if hashlib.sha256(blob).hexdigest() == ran["sha256"]:
            break
    else:
        raise SystemExit(f"{path}: no committed version has the run's sha256 {ran['sha256'][:12]}")
    (work / path).parent.mkdir(parents=True, exist_ok=True)
    (work / path).write_bytes(blob)
for name in ("output", "scratch", "runs", "src"):
    if not (work / name).exists():
        (work / name).symlink_to(repo / name)
print(work)
