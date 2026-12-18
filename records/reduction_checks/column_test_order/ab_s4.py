"""A/B of Eureka! 1.4's Stage 4 column test (`get_outliers`, mad_sigma) with mask_columns applied before it or not.

usage:
  ab_s4.py census WORK OUT.jsonl TARGET:DET:VARIANT ...   both arms of the test only (Stage 4 stops right after it)
  ab_s4.py run WORK ARM TARGET DET VARIANT                full Stage 4 with ARM asis (shipped) or premask

WORK is a work folder outside the repo. Inputs are copied from data/inhouse_reductions/<TARGET> into
WORK/runs/<TARGET>/ (Stage 3 run folder, bins file, limb-darkening model); the saved Stage 4 control file is reused
with paths repointed. Nothing under data/ is written.
"""

import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))
import ld_repairs  # noqa: E402  (the driver's repairs)
import reduce  # noqa: E402
from eureka.S4_generate_lightcurves import outliers as outl  # noqa: E402
from eureka.S4_generate_lightcurves import s4_genLC  # noqa: E402

SHIPPED = outl.get_outliers


class Stop(Exception):
    """Raised to end Stage 4 right after the column test."""


def ecf_value(text, key):
    """Return the value of KEY in the control-file TEXT."""
    return re.search(rf"^{key}\s+(\S+)", text, re.M).group(1)


def setup(work, target, det, variant, arm):
    """Copy the Stage 3 inputs into WORK and write the repointed Stage 4 control file for one arm."""
    src = PAPER / "data/inhouse_reductions" / target
    ecf_src = next((src / "ecf" / det / f"s4_{variant}").glob("S4_*.ecf"))
    label = ecf_src.name[3:-4]
    text = ecf_src.read_text()
    run = Path(work) / "runs" / target
    s3rel = ecf_value(text, "inputdir")
    s3dst = run / s3rel
    if not s3dst.exists():
        shutil.copytree(src / s3rel, s3dst)
    inp = run / "inputs" / f"{det}_{variant}"
    inp.mkdir(parents=True, exist_ok=True)
    bins_name = Path(ecf_value(text, "wave_input")).name
    shutil.copy(src / det / bins_name, inp / bins_name)
    shutil.copy(src / "ecf" / det / f"s4_{variant}" / reduce.LD_MODEL_FILE, inp / reduce.LD_MODEL_FILE)
    subs = {
        "topdir": f"{run}/",
        "outputdir": f"{det}/Stage4_{variant}_{arm}/",
        "wave_input": str(inp / bins_name),
        "custom_si_grid": str(inp / reduce.LD_MODEL_FILE),
        "isplots_S4": "0",
    }
    for k, v in subs.items():
        text, n = re.subn(rf"^({k}\s+)\S+", lambda m, v=v: m.group(1) + v, text, flags=re.M)
        assert n == 1, k
    ecf_dir = run / "ecf" / f"{det}_{variant}_{arm}"
    ecf_dir.mkdir(parents=True, exist_ok=True)
    (ecf_dir / ecf_src.name).write_text(text)
    return label, ecf_dir


def premasked(meta, spec):
    """Return a copy of SPEC with the mask_columns masked before the column test."""
    spec2 = spec.copy(deep=True)
    cols = np.isin(spec2.optmask.x.values, np.asarray(meta.mask_columns, dtype=int))
    spec2.optmask[:, cols] = True
    return spec2


def clip_stats(pp):
    """Return the spread, median and column count of the masked MAD and deviation arrays."""
    out = {}
    for k in ("mad", "dev"):
        m = pp[f"masked_{k}"]
        good = m.compressed()
        out[f"{k}_std"] = float(np.std(good))
        out[f"{k}_med"] = float(np.median(good))
        out[f"{k}_ncols"] = int(m.size)
    return out


def census(work, out_path, items):
    """Run both arms of the column test for each TARGET:DET:VARIANT and append one record each to OUT_PATH."""
    reduce.require_repaired_eureka()
    ld_repairs.repair_ld_bands()
    for item in items:
        target, det, variant = item.split(":")
        label, ecf_dir = setup(work, target, det, variant, "census")
        rec = {"target": target, "det": det, "variant": variant}

        def both(meta, spec, rec=rec):
            masked = set(int(c) for c in meta.mask_columns)
            a, pa = SHIPPED(meta, spec)
            b, pb = SHIPPED(meta, premasked(meta, spec))
            a, b = set(int(c) for c in a), set(int(c) for c in b)
            rec.update(
                n_mask_columns=len(masked),
                asis=sorted(a),
                premask=sorted(b),
                asis_new=sorted(a - masked),
                premask_new=sorted(b - masked),
                asis_in_mask=sorted(a & masked),
                stats_asis=clip_stats(pa),
                stats_premask=clip_stats(pb),
                wave_min=float(meta.wave_min),
                wave_max=float(meta.wave_max),
            )
            raise Stop

        s4_genLC.get_outliers = both
        try:
            s4_genLC.genlc(label, ecf_path=str(ecf_dir) + "/")
        except Stop:
            pass
        rec["same"] = rec.get("asis_new") == rec.get("premask_new")
        with open(out_path, "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(
            "CENSUS",
            json.dumps(
                {
                    k: rec.get(k)
                    for k in ("target", "det", "variant", "n_mask_columns", "asis_new", "premask_new", "same")
                }
            ),
            flush=True,
        )


def run(work, arm, target, det, variant):
    """Run full Stage 4 of one visit with the column test applied as shipped (asis) or after masking (premask)."""
    reduce.require_repaired_eureka()
    ld_repairs.repair_ld_bands()
    label, ecf_dir = setup(work, target, det, variant, arm)
    if arm == "premask":
        s4_genLC.get_outliers = lambda meta, spec: SHIPPED(meta, premasked(meta, spec))
    else:
        assert arm == "asis"
    s4_genLC.genlc(label, ecf_path=str(ecf_dir) + "/")


if __name__ == "__main__":
    if sys.argv[1] == "census":
        census(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        run(*sys.argv[2:7])
