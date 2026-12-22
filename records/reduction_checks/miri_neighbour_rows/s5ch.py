"""Production Stage 5 (emcee, production seed) of the 6.75-7.00 um channel only: argv = arm, target. Run in the arm's tree."""
import json, os, sys, subprocess
from pathlib import Path
A = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows") / sys.argv[1]
sys.path.insert(0, str(A / "code/reduction_pipeline")); os.chdir(A / "code/reduction_pipeline")
import reduce as R
t, ch, n = sys.argv[2], 7, 20
top = R.topdir_of(t); assert str(top).startswith(str(A)), top
s = R.load_settings(t, "mirimage"); o = json.loads((top / "orbit.json").read_text())
e = R.render_s5(s, top, "sci", f"sci/chunk{ch:02d}", [c for c in range(n) if c != ch], R.channel_fit(s, o), o["detectors"]["mirimage"]["steps"])
subprocess.run([sys.executable, "-I", str(A / "code/reduction_pipeline/reduce.py"), "s5chunk", str(e), s["label"], str(1000 + ch)], check=True)
print("S5_DONE", sys.argv[1:], flush=True)
