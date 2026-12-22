"""Re-run Eureka! Stage 4 (not Stages 1-3) on the kept Stage 3 products with one alternative setting at a time.

usage: s4rerun.py PLANET DET VARIANT [VARIANT ...]     (VARIANT in VARIANTS, or ref = production settings)
Writes only compact LCData copies to lc/<planet>_<det>_<variant>.h5; the Stage 4 working folder is deleted after.
Limb darkening is not recomputed (compute_ld False): the fits use the production coefficients.
"""
import glob
import os
import pathlib
import re
import shutil
import sys

import h5py
import numpy as np

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
HERE = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a")
PROD = PAPER / "data/inhouse_reductions"

VARIANTS = {
    "ref": {},
    "sig3": {"sigma": "3"},
    "sig4": {"sigma": "4"},
    "sig7": {"sigma": "7"},
    "noclip": {"clip_binned": "False"},
    "box20": {"box_width": "20"},
    "unbin": {"clip_unbinned": "True"},
    "std": {},  # standard (box-sum) extraction: SpecData's stdspec in place of optspec
    "oldS3": {},  # the earlier Stage 3 run on disk
}


def set_key(text, key, value):
    pat = re.compile(rf"^({re.escape(key)}\s+)\S+", re.M)
    if not pat.search(text):
        raise KeyError(key)
    return pat.sub(lambda m: m.group(1) + value, text, count=1)


def run(planet, det, var):
    out_lc = HERE / "lc" / f"{planet}_{det}_{var}.h5"
    if out_lc.exists():
        return
    W = HERE / "s4work" / f"{planet}_{det}_{var}"
    if W.exists():
        shutil.rmtree(W)
    (W / det).mkdir(parents=True)
    s3s = sorted(glob.glob(str(PROD / planet / det / "Stage3" / "S3_*")))
    ecf_src = glob.glob(str(PROD / planet / "ecf" / det / "s4_sci" / "S4_*.ecf"))[0]
    label = pathlib.Path(ecf_src).stem[3:]
    text = pathlib.Path(ecf_src).read_text()
    cur = re.search(r"^inputdir\s+(\S+)", text, re.M).group(1)  # production's Stage 3 run
    s3_name = cur.rstrip("/").split("/")[-1]
    if var == "oldS3":
        old = [p for p in s3s if os.path.basename(p) != s3_name]
        if len(old) != 1:
            raise ValueError("no unique earlier Stage 3 run")
        s3_name = os.path.basename(old[0])
    (W / det / "Stage3").mkdir()
    src3 = PROD / planet / det / "Stage3" / s3_name
    dst3 = W / det / "Stage3" / s3_name
    if var == "std":
        dst3.mkdir()
        for p in src3.iterdir():
            if p.is_dir():
                d = dst3 / p.name
                d.mkdir()
                for q in p.iterdir():
                    if q.name.endswith("_SpecData.h5"):
                        shutil.copy(q, d / q.name)
                        with h5py.File(d / q.name, "r+") as h:
                            h["optspec"][...] = h["stdspec"][...]
                            h["opterr"][...] = np.sqrt(np.clip(h["stdvar"][...], 0, None))
                    else:
                        os.symlink(q, d / q.name)
            else:
                os.symlink(p, dst3 / p.name)
    else:
        os.symlink(src3, dst3)
    text = set_key(text, "topdir", f"{W}/")
    text = set_key(text, "inputdir", f"{det}/Stage3/{s3_name}/")
    text = set_key(text, "outputdir", f"{det}/Stage4_{var}/")
    text = set_key(text, "compute_ld", "False")
    text = set_key(text, "isplots_S4", "0")
    text = text.replace("/scratch/frozen/66d4a26/", "/")  # bins file: the product folder itself
    for k, v in VARIANTS[var].items():
        text = set_key(text, k, v)
    ecf_dir = W / "ecf"
    ecf_dir.mkdir()
    (ecf_dir / f"S4_{label}.ecf").write_text(text)
    from eureka.S4_generate_lightcurves import s4_genLC

    s4_genLC.genlc(label, ecf_path=str(ecf_dir) + "/")
    f = glob.glob(str(W / det / f"Stage4_{var}" / "S4_*" / "ap*" / "*LCData.h5"))
    if len(f) != 1:
        raise RuntimeError(f"{planet} {det} {var}: {len(f)} LCData files")
    (HERE / "lc").mkdir(exist_ok=True)
    shutil.copy(f[0], out_lc)
    shutil.rmtree(W)


if __name__ == "__main__":
    planet, det = sys.argv[1], sys.argv[2]
    for v in sys.argv[3:]:
        run(planet, det, v)
        print("done", planet, det, v, flush=True)
