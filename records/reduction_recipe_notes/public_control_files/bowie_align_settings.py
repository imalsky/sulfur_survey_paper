"""Tabulate the published BOWIE-ALIGN Eureka! control files beside this survey's templates.

The files are those of Zenodo records 14779026 (WASP-15b, two Eureka! reductions), 15097695 (TrES-4b) and
18682265 (HAT-P-30b), unpacked under data/published_spectra/raw/. One line per setting and stage; the mark says
whether the published files agree with each other and with the survey. See docs/records/public_control_files_source.md
for the records.
"""

import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
PAPER = HERE.parents[2]
RAW = PAPER / "data" / "published_spectra" / "raw"
OURS = PAPER / "code" / "reduction_pipeline" / "templates"
W15_R1 = RAW / "zenodo_14779026" / "extraction_input_files" / "Eureka_r1" / "Eureka_WASP-15b_control_files"
W15_R2 = RAW / "zenodo_14779026" / "extraction_input_files" / "Eureka_r2"
TRES4 = RAW / "zenodo_15097695" / "extraction_input_files" / "eureka"
H30 = RAW / "zenodo_18682265" / "unpacked" / "eureka" / "Eureka_extraction_files"
# Settings that only say where files are, how many CPUs to use or what to plot.
SKIP = (
    "topdir",
    "inputdir",
    "outputdir",
    "isplots",
    "nplots",
    "vmin",
    "vmax",
    "hide_plots",
    "verbose",
    "ncpu",
    "nfiles",
    "max_memory",
    "time_axis",
    "testing",
    "save_output",
    "exotic_ld_direc",
    "exotic_ld_file",
    "maximum_cores",
    "suffix",
    "nbin_plot",
)
STAGES = ("S1", "S2", "S3", "S4", "S5")


def read_control(path: pathlib.Path) -> dict[str, str]:
    """Return the settings of one control file: the first word is the key, the text before '#' the value."""
    settings = {}
    for line in path.read_text(errors="replace").splitlines():
        body = line.split("#", 1)[0].strip()
        if body:
            key, *value = body.split(None, 1)
            settings[key] = " ".join("".join(value).split())
    return settings


def sources(stage: str) -> dict[str, pathlib.Path]:
    """Return the files of one stage, published first and the survey's template last."""
    if stage == "EPF":
        return {
            "H30 nrs1": H30 / "S5_fit_par_nrs1.epf",
            "H30 nrs2": H30 / "S5_fit_par_nrs2.epf",
            "W15 r1 nrs1": W15_R1 / "S5_fit_par_nrs1.epf",
            "W15 r1 nrs2": W15_R1 / "S5_fit_par_nrs2.epf",
            "T4 white nrs1": TRES4 / "S5_fit_par_nrs1-WL.epf",
            "T4 nrs1": TRES4 / "S5_fit_par_nrs1.epf",
            "T4 nrs2": TRES4 / "S5_fit_par_nrs2.epf",
            "survey": OURS / "S5.epf",
        }
    return {
        "H30 nrs1": H30 / f"{stage}_nirspec_HAT-P-30_nrs1.ecf",
        "H30 nrs2": H30 / f"{stage}_nirspec_HAT-P-30_nrs2.ecf",
        "W15 r1 nrs1": W15_R1 / f"{stage}_nirspec_WASP-15_nrs1.ecf",
        "W15 r1 nrs2": W15_R1 / f"{stage}_nirspec_WASP-15_nrs2.ecf",
        "W15 r2 nrs1": W15_R2 / f"{stage}_wasp15b_nrs1.ecf",
        "W15 r2 nrs2": W15_R2 / f"{stage}_wasp15b_nrs2.ecf",
        "T4 nrs1": TRES4 / f"{stage}_nirspec_T4_nrs1.ecf",
        "T4 nrs2": TRES4 / f"{stage}_nirspec_T4_nrs2.ecf",
        "survey": OURS / f"{stage}.ecf",
    }


def main() -> None:
    """Print, for each stage, every setting of the published files beside the survey template with its mark."""
    for record in (W15_R1, W15_R2, TRES4, H30):
        if not record.is_dir():
            sys.exit(
                f"missing {record}: unpack the record's extraction_input_files archive there "
                "(docs/records/public_control_files_source.md)"
            )
    print("mark: '=' published files agree and the survey matches; '*' they agree and the survey differs;")
    print("      '?' they disagree with each other. '-' means the file does not set the key.")
    for stage in (*STAGES, "EPF"):
        data = {name: read_control(path) for name, path in sources(stage).items() if path.exists()}
        names = list(data)
        keys = [k for name in names for k in data[name] if not k.startswith(SKIP)]
        print(f"\n===== {stage} | " + " | ".join(names))
        for key in dict.fromkeys(keys):
            values = [data[name].get(key, "-") for name in names]
            published = {v for v in values[:-1] if v != "-"}
            mark = "?" if len(published) > 1 else ("=" if values[-1] in published else "*")
            print(f"{mark} {key:28s} | " + " | ".join(v[:40] for v in values))


if __name__ == "__main__":
    main()
