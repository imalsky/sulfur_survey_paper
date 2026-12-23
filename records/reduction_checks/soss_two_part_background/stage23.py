"""Stages 2 and 3 of one arm, shared by two_arm.py and (from kept rate files) main(). usage: stage23.py VISIT_DIR ARM_DIR one|two RATE_DIR"""
import logging, os, shutil, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
import soss_stage123 as S
from exotedrf.utils import format_out_frames
log = logging.getLogger("two_arm")


def run(res, c, name, work, visit):
    diff = {"BackgroundStep": {"differential": True}} if name == "two" else {}
    k2, k3 = {**S.stage_kwargs(2, c), **diff}, S.stage_kwargs(3, c)
    frames = format_out_frames(c["baseline_ints"])
    G = S.GROUPS["2"]
    for groups, tag in ((G[:5], "before_bkg"), (G[5:6], "after_bkg"), (G[6:7], "after_1f")):
        res = S.run_groups(2, groups, res, k2)
        np.save(work / f"oot_{tag}.npy", np.nanmedian(np.concatenate([m.data for m in res])[frames], axis=0))
    res = S.run_groups(2, G[7:], res, k2)
    pm = visit / "exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models"
    shutil.copytree(pm, work / S.OUT / "Stage3" / "phoenix_models", dirs_exist_ok=True)
    S.stage_function(3)(res, **k3)
    shutil.rmtree(work / S.OUT / "Stage3" / "phoenix_models")
    log.info("ARM_COMPLETE")


if __name__ == "__main__":
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(asctime)s %(message)s", force=True)
    from exotedrf.utils import parse_config
    from jwst import datamodels
    visit, work, name, rates = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
    c = parse_config(str(work.parent / "secondpass.yaml"))
    S.no_multiprocessing_locks()
    os.chdir(work)
    res = []
    for k, u in enumerate(sorted(Path(c["input_dir"]).glob("*_nis_uncal.fits"))):
        with datamodels.open(str(rates / f"seg{k}.fits")) as m:
            m = m.copy()
        m.meta.filename = u.name.replace("uncal.fits", "gainscalestep.fits")
        assert m.meta.exposure.segment_number == k + 1
        res.append(m)
    run(res, c, name, work, visit)
