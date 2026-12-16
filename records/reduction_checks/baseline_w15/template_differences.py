"""Print every setting that differs between the baseline's Eureka! control files and the survey's templates.

usage: template_differences.py THEIR_DIR OUR_TEMPLATE_DIR LABEL    (LABEL as in S3_LABEL_nrs1.ecf)
Each line is one rung of the baseline ladder. "<absent>" means the file does not set the key, so the default of
that Eureka! version applies. "(per target)" marks a value the driver fills in for each visit.
"""

import pathlib
import sys

SKIP = {
    "topdir",
    "inputdir",
    "outputdir",
    "ncpu",
    "nfiles",
    "max_memory",
    "indep_vars",
    "verbose",
    "isplots_S1",
    "isplots_S2",
    "isplots_S3",
    "isplots_S4",
    "isplots_S5",
    "hide_plots",
    "testing_S1",
    "testing_S2",
    "testing_S3",
    "testing_S4",
    "testing_S5",
    "ftsoutput",
    "fit_par",
    "ld_file",
    "exotic_ld_direc",
    "save_output",
    "save_fluxdata",
    "interp_nan",
    "force_reload",
    "nplots",
    "vmin",
    "vmax",
    "time_axis",
    "ld_from_S4",
    "ld_file",
}


def read(path):
    """Return the key-value settings of a control file as a dict of strings."""
    out = {}
    for line in pathlib.Path(path).read_text(errors="ignore").splitlines():
        line = line.split("#")[0].strip()
        if line:
            k, _, v = line.partition(" ")
            out[k] = " ".join(v.split())
    return out


theirs_dir, ours_dir, label = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3]
for stage in ("S1", "S2", "S3", "S4", "S5"):
    ours = read(ours_dir / f"{stage}.ecf")
    for det in ("nrs1", "nrs2"):
        theirs = read(theirs_dir / f"{stage}_{label}_{det}.ecf")
        for k in sorted(set(theirs) | set(ours)):
            if k in SKIP:
                continue
            a, b = theirs.get(k, "<absent>"), ours.get(k, "<absent>")
            if a != b and not b.startswith("$"):
                print(f"{stage} {det} {k:28s} theirs {a:28s} ours {b}")
            elif b.startswith("$"):
                print(f"{stage} {det} {k:28s} theirs {a:28s} ours {b} (per target)")
