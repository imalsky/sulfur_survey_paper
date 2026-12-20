"""Run the driver's Eureka! Stage 1 (templates/nircam/S1.ecf) on one work copy, dumping each step's output.

usage: run_steps.py VARIANT_DIR [--ideal] [--dump STEP,...] [--skip-jump] [--weighting W]
  VARIANT_DIR holds uncal/; writes ecf/, out/ and dump/<k>_<step>_{sci,gdq}.npy.
  --ideal   multiply the linearized ramps (after the linearity step) by f above the off-trace level on the tool's
            injected pixels, in float: an exact 1 % change that skips the tool's raw-space construction.
"""

import argparse
import csv
import string
import sys
from pathlib import Path

import numpy as np

TPL = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline/templates/nircam/S1.ecf")
W = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work")
SEG = "jw01274002001_04103_00001-seg009_nrcalong_uncal"
RAN = [
    "group_scale",
    "dq_init",
    "saturation",
    "superbias",
    "refpix",
    "linearity",
    "dark_current",
    "jump",
    "ramp_fit",
    "gain_scale",
]  # the steps the template runs on NIRCam (ipc, persistence, charge_migration,
#                                   picture_frame and clean_flicker_noise are skipped and pass the model through)


def plan():
    """f [nint, nc], columns, injected and reference rows of the tool's injection of this segment."""
    sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/raw_injection")
    from astropy.io import fits
    from inject_uncal import MODES, PPM, ColumnPlan, flux_ratio, pixel_masks, read_orbit

    uncal = W / "orig/uncal" / f"{SEG}.fits"
    head = fits.getheader(uncal)
    with fits.open(uncal) as h:
        t = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
        num = np.asarray(h["INT_TIMES"].data["integration_number"])
    t = t[np.searchsorted(num, np.arange(head["INTSTART"], head["INTEND"] + 1))]
    with (W / "inj/uncal" / f"{SEG}_injected_columns.csv").open() as fh:
        rows = list(csv.DictReader(fh))
    col = np.array([int(r["column"]) for r in rows])
    trace = np.array([int(r["trace_row"]) for r in rows])
    p = ColumnPlan(col, *(np.array([float(r[n]) for r in rows]) for n in ("wave_um", "delta_depth_ppm", "u1", "u2")))
    p = ColumnPlan(p.columns, p.wave_um, p.delta_depth * PPM, p.u1, p.u2)
    f = flux_ratio(t, read_orbit(W / "inputs/orbit.json", "nrcalong", 3.52474859), p)
    inj, ref = pixel_masks(col, trace, {}, 64, (5, 64), MODES[head["EXP_TYPE"]])
    return f, col, inj, ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("top", type=Path)
    ap.add_argument("--ideal", action="store_true")
    ap.add_argument(
        "--real", action="store_true", help="multiply each injected column's whole ramps by f after dark_current"
    )
    ap.add_argument("--dump", default=",".join(RAN[2:]))
    ap.add_argument("--skip-jump", action="store_true")
    ap.add_argument("--weighting", default=None)
    a = ap.parse_args()

    from eureka.S1_detector_processing.s1_process import rampfitJWST
    from jwst.pipeline.calwebb_detector1 import Detector1Pipeline

    top = a.top
    dump = top / "dump"
    dump.mkdir(exist_ok=True)
    (top / "ecf").mkdir(exist_ok=True)
    v = dict(
        detector="nrcalong",
        ncpu="2",
        ignore_low="None",
        min_file_integrations="100",
        topdir=f"{top}/",
        inputdir="uncal/",
        outputdir="out/",
    )
    text = string.Template(TPL.read_text()).substitute(v)
    if a.skip_jump:
        text = text.replace("skip_jump           False", "skip_jump           True")
        assert "skip_jump           True" in text
    if a.weighting:
        text += f"\ndefault_ramp_fit_weighting {a.weighting}\n"
    (top / "ecf" / "S1_check_nrcalong.ecf").write_text(text)
    want = set(a.dump.split(","))
    ideal = plan() if a.ideal else None
    real = plan() if a.real else None

    orig_process = Detector1Pipeline.process
    count = [0]

    def wrap(name, step):
        run = step.run

        def wrapped(*args, **kw):
            res = run(*args, **kw)
            count[0] += 1
            tag = f"{count[0]:02d}_{name}"
            print(f"DUMP {tag} skip={getattr(step, 'skip', False)}", flush=True)
            model = res[1] if isinstance(res, tuple) else res  # ramp_fit returns (rate, rateints)
            if name == "linearity" and ideal is not None:
                f, col, inj, ref = ideal
                d = model.data  # [nint, ngroup, ny, nx], linearized DN
                for j, c in enumerate(col):
                    level = np.median(d[:, :, ref[j], c], axis=2)  # [nint, ngroup]
                    d[:, :, inj[j], c] += (
                        (f[:, j] - 1)[:, None, None] * (d[:, :, inj[j], c] - level[:, :, None])
                    ).astype(d.dtype)
                print("IDEAL applied after linearity", flush=True)
            if name == "dark_current" and real is not None:
                f, col, _, _ = real
                model.data[:, :, :, col] *= f[:, None, None, :].astype(model.data.dtype)
                print("REAL applied after dark_current", flush=True)
            if model is not None and name in want and np.ndim(model.data) >= 3:
                np.save(dump / f"{tag}_sci.npy", np.array(model.data, dtype=np.float32))
                gdq = getattr(model, "groupdq", None)
                dq = gdq if gdq is not None and np.ndim(gdq) == 4 else getattr(model, "dq", None)
                if dq is not None:
                    np.save(dump / f"{tag}_gdq.npy", np.array(dq))
            return res

        return wrapped

    def process(self, input_data):
        for name in RAN:
            step = getattr(self, name)
            step.run = wrap(name, step)
        print(
            "CONFIG jump skip",
            self.jump.skip,
            self.jump.rejection_threshold,
            self.jump.minimum_sigclip_groups,
            self.jump.maximum_cores,
            "ramp_fit",
            self.ramp_fit.algorithm,
            self.ramp_fit.weighting,
            flush=True,
        )
        return orig_process(self, input_data)

    Detector1Pipeline.process = process
    rampfitJWST("check_nrcalong", ecf_path=f"{top}/ecf/")


if __name__ == "__main__":
    main()
