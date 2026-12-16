"""Every Stage 1-4 setting that differs between the WASP-15b baseline and the survey driver, after Eureka!'s defaults.

usage: resolved_settings.py WORK_DIR
Both control files of each stage and detector go through Eureka!'s own settings classes, so a key that a file leaves
out takes that version's default and an old name or value is read as 1.4 reads it. The baseline is the published
file with the decided departures (BASE). The driver's file is rendered by the driver for a G395H target (the
settings do not depend on the target, except the stellar parameters). Paths, plots and CPU counts are not listed.
"""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / "code" / "reduction_pipeline"))
import reduce  # noqa: E402
import run_baseline  # noqa: E402
from eureka.S1_detector_processing.s1_meta import S1MetaClass  # noqa: E402
from eureka.S2_calibrations.s2_meta import S2MetaClass  # noqa: E402
from eureka.S3_data_reduction.s3_meta import S3MetaClass  # noqa: E402
from eureka.S4_generate_lightcurves.s4_meta import S4MetaClass  # noqa: E402

TARGET = "HAT-P-30b"
CLASSES = {
    1: (S1MetaClass, "set_NIR_defaults"),
    2: (S2MetaClass, "set_NIRSpec_defaults"),
    3: (S3MetaClass, "set_NIRSpec_defaults"),
    4: (S4MetaClass, None),
}
# The decided departures from the published files, and the keys that 1.4 names differently (run_baseline.py)
BASE = {
    1: {"jump_rejection_threshold": 6.0},
    4: {
        "clip_unbinned": False,
        "clip_binned": True,
        "sigma": 5,
        "box_width": 5,
        "compute_ld": "exotic-ld",
        "exotic_ld_grid": "stagger",
        "mad_sigma": None,
    },
}
NOT_A_SETTING = {
    "topdir",
    "inputdir",
    "outputdir",
    "folder",
    "filename",
    "params",
    "lines",
    "eventlabel",
    "datetime",
    "version",
    "ncpu",
    "maximum_cores",
    "nfiles",
    "max_memory",
    "hide_plots",
    "verbose",
    "suffix",
    "exotic_ld_direc",
    "wave_input",
    "wave_min",
    "wave_max",
    "custom_bin_file",
    "teff",
    "logg",
    "metallicity",
    "nplots",
    "spam_file",
    "mask_file",
    "inputdir_raw",
    "outputdir_raw",
    "stage",
}


def resolved(cls, method, folder, name, det, changes):
    """Return the settings of one control file after Eureka! has applied its defaults, without NOT_A_SETTING keys."""
    meta = cls(folder=str(folder), file=name)
    for key, value in changes.items():
        setattr(meta, key, value)
    meta.inst, meta.inst_detector, meta.inst_grating = "nirspec", det, "g395h"
    if cls is S4MetaClass:  # Stage 4 reads these from the Stage 3 record; any value serves here
        meta.spec_hw, meta.bg_hw = 4, 8
    if method:
        getattr(meta, method)()
    meta.set_defaults()
    return {k: v for k, v in vars(meta).items() if k not in NOT_A_SETTING and not k.startswith("isplots")}


work = pathlib.Path(sys.argv[1])
reduce.newest_dir = lambda topdir, det, folder: f"{det}/{folder}/"
reduce.write_bins = lambda s, topdir, variant, masked: ("bins.txt", 2.8, 5.2)
reduce.stage3_record = lambda run: {"masked_columns": []}
for stage, (cls, method) in CLASSES.items():
    for det in ("nrs1", "nrs2"):
        s = reduce.load_settings(TARGET, det)
        reduce.render(s, stage, work, work / "ecf", "sci")
        ours = resolved(cls, method, work / "ecf", f"S{stage}_{s['label']}.ecf", det, {})
        theirs = resolved(
            cls, method, run_baseline.CONTROL, f"S{stage}_nirspec_WASP-15_{det}.ecf", det, BASE.get(stage, {})
        )
        for key in sorted(set(ours) | set(theirs)):
            a, b = theirs.get(key, "<no such key>"), ours.get(key, "<no such key>")
            if repr(a) != repr(b):
                print(f"S{stage} {det} {key:30s} baseline {a!r:26} driver {b!r}")
