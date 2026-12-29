"""WASP-39b NRS1 from all readings, 1-35 and 36-70, in a copy of the reduction: run.py part N | run.py spectra.

part N: download raw segment N, run Stage 1 with a ramp fit of each set of readings, save the rates and the light of each
reading pair, and delete that download. spectra: Stages 2 and 3 of each set. Writes only beside this file, where tree/
holds a copy of code/, links to records/ and the reference data, and the visit's orbit.json.
"""
import shutil
import subprocess
import sys
import os
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
DRIVER, TOP = HERE / "tree/code/reduction_pipeline", HERE / "tree/data/inhouse_reductions/WASP-39b"
sys.path.insert(0, str(DRIVER))
os.chdir(DRIVER)
import reduce as R  # noqa: E402

if R.topdir_of("WASP-39b") != TOP:
    raise SystemExit("the driver is not the copy")
TARGET, DET, FREE_GB = "WASP-39b", "nrs1", 15
GROUPS = {"early": (0, 34), "late": (35, 69)}
ARMS = ("all", *GROUPS)


def check_room(need_gb):
    line = next(l for l in subprocess.run(["quota"], capture_output=True, text=True).stdout.splitlines() if "/dev/sda1" in l).split()
    free = (int(line[2]) - int(line[1].strip("*"))) / 1024**2
    print(f"home free {free:.1f} GB, need {need_gb}", flush=True)
    if free < need_gb + FREE_GB:
        raise SystemExit("stop: too little room on the home disk")


def part(n):
    from eureka.S1_detector_processing import ramp_fitting, s1_process
    from jwst.gain_scale.gain_scale_step import GainScaleStep

    check_room(4)
    raw = TOP / "uncal"
    subprocess.run([sys.executable, "-I", str(DRIVER / "query_mast.py"), "1366", "3", str(raw), "download", DET, str(n)], check=True)
    file = next(raw.glob(f"*seg{n:03d}_{DET}_uncal.fits"))
    fit, save, rates = ramp_fitting.Eureka_RampFitStep.process, s1_process.EurekaS1Pipeline.save_model, {}

    def fit_each(self, model):
        if model.data.shape[1] != 70:
            raise ValueError(f"{model.data.shape[1]} readings, expected 70")
        parts = {a: model.copy() for a in GROUPS}
        result = fit(self, model)
        for a, m in parts.items():
            self.firstgroup, self.lastgroup = GROUPS[a]
            rates[a] = GainScaleStep.call(fit(self, m)[1])
        self.firstgroup = self.lastgroup = None
        return result

    def keep(self, model, suffix=None, *args, **kwargs):
        if suffix == "rateints":
            rates["all"] = model.copy()
            return None
        return save(self, model, suffix, *args, **kwargs)

    ramp_fitting.Eureka_RampFitStep.process, s1_process.EurekaS1Pipeline.save_model = fit_each, keep
    R.run_stage(TARGET, DET, 1)
    for a in ARMS:
        (HERE / "rates" / a).mkdir(exist_ok=True)
        rates[a].save(str(HERE / "rates" / a / file.name.replace("_uncal", "_rateints")))
    rates.clear()
    pairs(file, n)
    file.unlink()
    print(f"PART {n} DONE", flush=True)


def pairs(file, n):
    """Light of each reading pair, by nir_ramps.py."""
    source = (R.PAPER / "records/reduction_checks/miri_count_rate/even_shift/nir_ramps.py")
    space = {"__name__": "nir"}
    argv, sys.argv = sys.argv, ["", TARGET, DET, "1"]
    exec(source.read_text(), space)
    sys.argv = argv
    n0, t, lin, _, lev, good, peak = space["one"](str(file))
    np.savez(HERE / f"pairs/{n}.npz", n0=n0, t=t, lin=lin, level=lev, good=good, peak=peak)


def spectra():
    stage1 = TOP / R.newest_dir(TOP, DET, "Stage1")
    for a in ARMS:
        check_room(3)
        files = sorted((HERE / "rates" / a).glob("*rateints.fits"))
        if len(files) != 3:
            raise SystemExit(f"{a}: {len(files)} rate files")
        for f in files:
            (stage1 / f.name).symlink_to(f)
        R.run_stage(TARGET, DET, 2)
        R.run_stage(TARGET, DET, 3)
        for f in files:
            (stage1 / f.name).unlink()
        stage3 = TOP / R.newest_dir(TOP, DET, "Stage3", R.revision_of(TARGET))
        with h5py.File(next(stage3.glob("*/S3_*_SpecData.h5"))) as f:
            np.savez_compressed(HERE / f"out/WASP-39b_nrs1_{a}_hw4_spec.npz", time=f["time"][:], wave=f["wave_1d"][:], **{k: f[k][:].astype(np.float32) for k in ("optspec", "opterr")})
        shutil.rmtree(TOP / R.newest_dir(TOP, DET, "Stage2"))
        shutil.rmtree(stage3)
        print("SPECTRUM", a, flush=True)


if __name__ == "__main__":
    part(int(sys.argv[2])) if sys.argv[1] == "part" else spectra()
