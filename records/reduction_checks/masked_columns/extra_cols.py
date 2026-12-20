"""Read-only: Stage 4 columns masked in every integration that are not in the wanted list (static + mask), with
the Stage 3 all-masked columns and Eureka!'s MAD outlier columns from the Stage 4 log, for the masked visits."""
import glob, re, sys
from pathlib import Path
import h5py, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/52c9295/code/reduction_pipeline")
import reduce as r
for target, det in (("WASP-39b_SOSS", "order1"), ("WASP-39b_SOSS", "order2"), ("WASP-96b_SOSS", "order1"),
                    ("WASP-107b_SOSS", "order1")):
    s = r.load_settings(target, det); top = r.topdir_of(target)
    st3 = r.newest_dir(top, det, "Stage3", s["stage3_revision"])
    x, wave = r.stage3_columns(top, st3, det)
    want = set(r.stage3_record(str(top / st3))["masked_columns"]) | set(x[r.in_published_mask(s, wave)].tolist())
    with h5py.File(glob.glob(str(top / st3 / "*" / "S3_*_SpecData.h5"))[0], "r") as f:
        m3 = np.asarray(f["optmask"][:]).astype(bool) if "optmask" in f else None
    s3_all = set(x[m3.reshape(-1, m3.shape[-1]).all(axis=0)].tolist()) if m3 is not None and m3.shape[-1] == x.size else set()
    for grid in ("sci", "pub"):
        d = Path(glob.glob(str(top / det / f"Stage4_{grid}" / "S4_*" / "*" / "S4_*.ecf"))[0]).parent
        with h5py.File(glob.glob(str(d / "S4_*_SpecData.h5"))[0], "r") as f:
            sx, om = np.asarray(f["x"][:]), np.asarray(f["optmask"][:]).astype(bool)
        full = set(sx[om.all(axis=0)].tolist())
        log = (glob.glob(str(d / "S4_*.log")))[0]
        mad = re.findall(r"Identified (\d+) outlier columns", open(log).read())
        extra = sorted(full - want)
        print(f"{target} {det} {grid}: fully masked {len(full)}, wanted {len(want)}, wanted not fully masked "
              f"{len(want - full)}; extra {len(extra)} {extra[:20]}; of the extra, all-masked in Stage 3 "
              f"{len(set(extra) & s3_all)}; MAD outlier columns in log {mad}")
