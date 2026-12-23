"""Second exoTEDRF pass of one SOSS visit, twice from the same reference-pixel-corrected ramps: one background scale (control, the
production recipe) and exoTEDRF 2.0.0's two-scale option (BackgroundStep differential=True at the group and the integration level).

usage (exoTEDRF python -E -s): two_arm.py VISIT_DIR OUT_DIR
The production second-pass yaml and its first-pass inputs (pixel flags, white light curve, centroids) are read as they are, so the only
difference between the arms is the background option. Ramps stay in memory; one segment's rate file at a time touches the disk.
"""
import copy, fcntl, logging, os, shutil, sys, time
from pathlib import Path
import numpy as np

CODE = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
sys.path.insert(0, str(CODE))
import soss_stage123 as S

visit, outdir = Path(sys.argv[1]), Path(sys.argv[2])
logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(asctime)s %(message)s", force=True)
log = logging.getLogger("two_arm")
from exotedrf.utils import format_out_frames, parse_config
from jwst import datamodels

text = (visit / "ecf/soss/secondpass.yaml").read_text()
FROZEN = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/"
import re
text = re.sub(re.escape(FROZEN) + r"[0-9a-f]+/", "/home/imalsky/VULCAN_Project/sulfur_survey_paper/", text)
outdir.mkdir(parents=True, exist_ok=True)
(outdir / "secondpass.yaml").write_text(text)
c = parse_config(str(outdir / "secondpass.yaml"))
S.no_multiprocessing_locks()
uncal = sorted(str(f) for f in Path(c["input_dir"]).glob("*_nis_uncal.fits"))
from astropy.io import fits
uncal = [f for f in uncal if fits.getheader(f)["FILTER"] == "CLEAR"]
log.info("uncal %s", uncal)
base = S.stage_kwargs(1, c)
S.check_signature(S.stage_function(1), base)
work0 = outdir / "common"; work0.mkdir(exist_ok=True); os.chdir(work0)
ramps = S.run_groups(1, S.GROUPS["1a"][:4], S.open_ramps(uncal), base)
log.info("COMMON_DONE")


def ramp_fit(jumps, kwargs, work):
    """Flag jumps in and fit each segment (each is independent of the others) in a forked child; one rate file at a time on disk (a file lock over both arms), read back into memory."""
    lock = outdir.parent / "disk.lock"
    kids = []
    names = [Path(u).name.replace("uncal.fits", "gainscalestep.fits") for u in uncal]
    for k, j in enumerate(jumps):
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:
            code = 1
            try:
                os.close(r)
                res = S.run_groups(1, [["JumpStep"], *S.GROUPS["1b"]], [j], kwargs)
                f = work / names[k]
                with open(lock, "w") as L:
                    fcntl.flock(L, fcntl.LOCK_EX)
                    res[0].save(str(f))
                    os.write(w, b"1")
                    while f.exists():
                        time.sleep(0.2)
                code = 0
            finally:
                os._exit(code)
        os.close(w)
        kids.append((pid, r, work / names[k]))
    out = {}
    import select
    open_r = {r: (k, f) for k, (_, r, f) in enumerate(kids)}
    while open_r:
        for r in select.select(list(open_r), [], [])[0]:
            k, f = open_r.pop(r)
            if os.read(r, 1) != b"1":
                raise RuntimeError(f"ramp fit of segment {k} failed")
            with datamodels.open(str(f)) as m:
                out[k] = m.copy()
            f.unlink()
            os.close(r)
    for pid, _, _ in kids:
        os.waitpid(pid, 0)
    return [out[k] for k in range(len(kids))]


def arm(name):
    work = outdir / name
    work.mkdir(exist_ok=True)
    os.chdir(work)
    fd = os.open(outdir / f"{name}.log", os.O_WRONLY | os.O_CREAT | os.O_TRUNC)
    os.dup2(fd, 1); os.dup2(fd, 2)
    diff = {"BackgroundStep": {"differential": True}} if name == "two" else {}
    k1 = {**S.stage_kwargs(1, c), **diff}
    res = S.run_groups(1, S.GROUPS["1a"][4:7], ramps, k1)
    res = ramp_fit(res, k1, work)
    log.info("RATES_DONE")
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import stage23
    stage23.run(res, c, name, work, visit)


kids = {}
sys.stdout.flush()
for name in ("one", "two"):
    pid = os.fork()
    if pid == 0:
        code = 1
        try:
            arm(name)
            code = 0
        except BaseException:
            import traceback
            traceback.print_exc()
        finally:
            sys.stdout.flush(); sys.stderr.flush()
            os._exit(code)
    kids[pid] = name
del ramps
for _ in range(2):
    pid, st = os.wait()
    log.info("arm %s exit %s", kids[pid], st)
    print("ARM_EXIT", kids[pid], st, flush=True)
