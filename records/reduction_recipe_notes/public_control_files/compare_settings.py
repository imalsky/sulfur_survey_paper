"""Tabulate the Stage 1 and Stage 3 settings of the public Eureka! control files by observing mode.

For each setting, print the values the public files use (with the number of visits) beside this survey's
template value. Run from anywhere: paths are relative to this file. See docs/records/public_control_files_source.md
for where the files come from.
"""

import collections
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
OURS = HERE.parents[2] / "code" / "reduction_pipeline" / "templates"
# Settings that only say where files are, how many CPUs to use or what to plot.
SKIP = {
    "ncpu",
    "nfiles",
    "max_memory",
    "topdir",
    "inputdir",
    "outputdir",
    "hide_plots",
    "verbose",
    "nplots",
    "vmin",
    "vmax",
    "time_axis",
    "isplots_S1",
    "isplots_S3",
    "testing_S1",
    "testing_S3",
    "save_output",
    "maximum_cores",
    "suffix",
}
# NIRSpec visits of the public set with one detector folder, by grating (from each program's MAST entry).
G395M = {"hat-p-12b/1281o2-NIRSpec", "wasp-166b/2062o3-NIRSpec"}


def read_ecf(path: pathlib.Path) -> dict[str, str]:
    """Return the settings of one control file: the first word is the key, the text before '#' the value."""
    settings = {}
    for line in path.read_text(errors="replace").splitlines():
        body = line.split("#", 1)[0].strip()
        if body:
            key, _, value = body.partition(" ") if " " in body else body.partition("\t")
            settings[key.strip()] = " ".join(value.split())
    return settings


def mode_of(visit: str, files: list[pathlib.Path]) -> str:
    """Return the observing mode of a public visit from its folder name and its detector folders."""
    if visit.endswith("NIRCam"):
        return "NIRCam grism"
    if visit.endswith("MIRI") or visit.endswith("NIRISS"):
        return "other"
    if visit in G395M:
        return "NIRSpec G395M"
    return "NIRSpec G395H" if any(p.parent.name.startswith("NRS") for p in files) else "NIRSpec PRISM"


def main() -> None:
    """Print the Stage 1 and 3 settings of the public files by mode beside the survey template, then the ERS files."""
    data = HERE / "TTV_JWST_paper" / "LC" / "data"
    by_mode: dict[str, dict[str, dict[str, collections.Counter]]] = collections.defaultdict(
        lambda: collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    )
    visits: dict[str, list[str]] = collections.defaultdict(list)
    for obs in sorted(p for p in data.glob("*/*") if p.is_dir()):
        files = sorted(obs.rglob("*.ecf"))
        visit = f"{obs.parent.name}/{obs.name}"
        if obs.name.startswith("NRS"):  # a planet folder with detector folders directly under it
            visit, files = obs.parent.name, sorted(obs.parent.rglob("*.ecf"))
        mode = mode_of(visit, files)
        if mode == "other" or visit in visits[mode]:
            continue
        visits[mode].append(visit)
        for stage in ("S1", "S3"):
            # one detector is enough: the public files use the same settings on NRS1 and NRS2
            stage_files = [p for p in files if p.name.startswith(stage + "_")]
            if stage_files:
                for key, value in read_ecf(stage_files[0]).items():
                    if key not in SKIP:
                        by_mode[mode][stage][key][value] += 1
    ours = {stage: read_ecf(OURS / f"{stage}.ecf") for stage in ("S1", "S3")}
    for mode in sorted(by_mode):
        print(f"\n===== {mode}: {len(visits[mode])} visits: {', '.join(visits[mode])}")
        for stage in ("S1", "S3"):
            print(f"-- {stage}  (setting | public values x visits | this survey's G395 template)")
            for key in sorted(by_mode[mode][stage]):
                counts = by_mode[mode][stage][key].most_common()
                public = "; ".join(f"{v} x{n}" for v, n in counts)
                mine = ours[stage].get(key, "(absent)")
                flag = "" if len(counts) == 1 and counts[0][0] == mine else "  <-- differs"
                print(f"{key:28s} | {public} | {mine}{flag}")
    ers = HERE / "ERS_NIRCam" / "ecf"
    print("\n===== ERS WASP-39b NIRCam F322W2 (Ahrer et al. 2023)")
    for stage in ("S1", "S3", "S4", "S5"):
        for path in sorted(ers.glob(f"{stage}_*.ecf")):
            print(f"-- {path.name}")
            for key, value in read_ecf(path).items():
                if key not in SKIP:
                    print(f"{key:28s} | {value}")


if __name__ == "__main__":
    sys.exit(main())
