"""Write TESTDIR/provenance.json (software versions, CRDS context, python) and copy the queued task commands.

usage: provenance.py TESTDIR TASKPREFIX ENV_PYTHON CRDS_CONTEXT_NOTE
"""

import glob
import json
import shutil
import subprocess
import sys
from pathlib import Path

testdir, prefix, py, crds = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
code = (
    "import sys,json;import importlib.metadata as m;d={'python':sys.version.split()[0]};"
    "[d.__setitem__(p,m.version(p)) for p in "
    "['jwst','stcal','stdatamodels','emcee','batman-package','numpy','astropy','crds'] if True];"
    "print(json.dumps(d))"
)
out = subprocess.run([py, "-I", "-c", code.replace("if True", "")], capture_output=True, text=True, check=False)
versions = json.loads(out.stdout) if out.returncode == 0 else {"error": out.stderr[-300:]}
eur = subprocess.run([py, "-I", "-c", "import eureka;print(eureka.__version__)"], capture_output=True, text=True)
versions["eureka"] = eur.stdout.strip().splitlines()[-1] if eur.stdout else "unknown"
(testdir / "provenance.json").write_text(
    json.dumps({"versions_stage5_env": versions, "crds_context_of_stage1_2": crds}, indent=1)
)
(testdir / "tasks").mkdir(exist_ok=True)
for f in glob.glob(str(testdir.parent / "pool" / "queue" / f"{prefix}-*.json")):
    shutil.copy(f, testdir / "tasks")
