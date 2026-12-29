"""Write WASP-80b's data and run file with the depths that Stagger limb darkening gives; errors and settings unchanged.

Use, from vulcan-retrieval: wasp80b_refit_inputs.py DEPTHS_DIR/WASP-80b.csv OUT_DIR   (depths from grid_depths.py)
"""

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(sys.argv[2])
SOURCE = Path("data/survey/wasp80b")
VISIT = {
    "F322W2_NRCALONG": "WASP-80b_F322W2",
    "F444W_NRCALONG": "WASP-80b_F444W",
    "MIRI_LRS_MIRIMAGE": "WASP-80b_MIRI_LRS",
}

SAME_EDGE_UM = 6e-4  # the depth table rounds its edges to 0.001

table = pd.read_csv(sys.argv[1])
data = HERE / "data"
data.mkdir(parents=True, exist_ok=True)
shutil.copy(SOURCE / "bin_correlation.npz", data)
for stem, visit in VISIT.items():
    name = f"{stem}_R100_total_err.csv"
    d = pd.read_csv(SOURCE / name, index_col=0)
    t = table[table.visit == visit]
    i = np.abs(t.lo_um.to_numpy()[:, None] - d["wave_low"].to_numpy()).argmin(axis=0)
    off = [np.abs(t[a].to_numpy()[i] - d[b]).max() for a, b in (("lo_um", "wave_low"), ("hi_um", "wave_hig"))]
    if max(off) > SAME_EDGE_UM:
        raise ValueError(f"{name}: bins of the depth table and of the data differ")
    new = np.sqrt(d["rp/rs"] ** 2 + t.stagger.to_numpy()[i] * 1e-6)
    for column in ("rp/rs_err_low", "rp/rs_err_hih"):
        d[column] *= d["rp/rs"] / new  # keeps the depth's error, 2 (Rp/R*) sigma
    d["rp/rs"] = new
    d.to_csv(data / name)
text = Path("runs/survey/wasp80b_all.yaml").read_text()
for old, line in (
    ("  run_label: WASP-80b\n", "  run_label: WASP-80b, Stagger limb darkening\n"),
    ("  obs_dir: data/survey/wasp80b\n", f"  obs_dir: {data}\n"),
    (
        "#   python tools/submit.py runs/survey/wasp80b_all.yaml --queue gpu_normal",
        f"#   python tools/submit.py {HERE}/wasp80b_stagger.yaml --queue gpu_long",
    ),
    (
        "72000              # 20 h governor: gpu_normal (24 h) less the 4 h headroom; resume to continue",
        "93600              # 26 h governor: with the 4 h headroom the job ends by 30 h, the test's cost limit",
    ),
):
    if text.count(old) != 1:
        raise ValueError(f"{old!r} is in the run file {text.count(old)} times")
    text = text.replace(old, line)
(HERE / "wasp80b_stagger.yaml").write_text(
    "# Side test, not a survey fit: the survey's WASP-80b run on the depths of Stagger limb darkening.\n" + text
)
