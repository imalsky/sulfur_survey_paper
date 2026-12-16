"""Build the register of reduction choices: one row per mode, stage and Eureka! setting.

For each setting the row holds Eureka!'s own default, this survey's template value, the values in the published
control files this survey follows for that mode (`recipe_files`), the values in other public control files
(`other_files`: a transit-timing study that ran Eureka! on many of these visits), and a status. The status is
worked out from those, unless `decisions.csv` (written by hand, one row per closed or open choice) gives one.
Choices that no control-file key expresses are in `outside_choices.csv`, also by hand, and are copied through.
Run with the reduction environment's Python: `python -E -s build_register.py`. It writes `choice_register.csv`
beside this file and `docs/records/open_choices.md`.
"""

import ast
import collections
import csv
import importlib.util
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
PAPER = HERE.parents[2]
TEMPLATES = PAPER / "code" / "reduction_pipeline" / "templates"
PUBLIC = HERE.parent / "public_control_files"
RAW = PAPER / "data" / "published_spectra" / "raw"
MODES = ("G395H", "G395M", "PRISM", "NIRCam", "SOSS", "MIRI")
STAGES = (1, 2, 3, 4, 5)
META = {
    1: "S1_detector_processing/s1_meta.py",
    2: "S2_calibrations/s2_meta.py",
    3: "S3_data_reduction/s3_meta.py",
    4: "S4_generate_lightcurves/s4_meta.py",
    5: "S5_lightcurve_fitting/s5_meta.py",
}
# The Eureka! function that holds each instrument's own defaults; the others apply to every instrument.
INSTRUMENT_DEFAULTS = {
    "G395H": "set_NIRSpec_defaults",
    "G395M": "set_NIRSpec_defaults",
    "PRISM": "set_NIRSpec_defaults",
    "NIRCam": "set_NIRCam_defaults",
    "SOSS": "set_NIRISS_defaults",
    "MIRI": "set_MIRI_defaults",
}
OTHER_INSTRUMENTS = ("WFC3", "Photometry", "photometric", "MIRI", "NIRCam", "NIRSpec", "NIRISS")
# Settings that only say where files are, how many CPUs to use, or what to plot or print.
HOUSEKEEPING = (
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
    "save_fluxdata",
    "exotic_ld_direc",
    "exotic_ld_file",
    "maximum_cores",
    "suffix",
    "nbin_plot",
    "interp_method",
    "force_reload",
    "pmap",
    "indep_batches",
    "eventlabel",
    "datetime",
    "filename",
    "folder",
)
# The published control files this survey follows, by mode: (label, path under PUBLIC or RAW with the stage as {s}).
BOWIE = "zenodo_14779026/extraction_input_files"
RECIPE_FILES = {
    "G395H": [
        ("H30 nrs1", RAW / "zenodo_18682265/unpacked/eureka/Eureka_extraction_files/{s}_nirspec_HAT-P-30_nrs1.ecf"),
        ("H30 nrs2", RAW / "zenodo_18682265/unpacked/eureka/Eureka_extraction_files/{s}_nirspec_HAT-P-30_nrs2.ecf"),
        ("W15 r1 nrs1", RAW / BOWIE / "Eureka_r1/Eureka_WASP-15b_control_files/{s}_nirspec_WASP-15_nrs1.ecf"),
        ("W15 r1 nrs2", RAW / BOWIE / "Eureka_r1/Eureka_WASP-15b_control_files/{s}_nirspec_WASP-15_nrs2.ecf"),
        ("W15 r2 nrs1", RAW / BOWIE / "Eureka_r2/{s}_wasp15b_nrs1.ecf"),
        ("W15 r2 nrs2", RAW / BOWIE / "Eureka_r2/{s}_wasp15b_nrs2.ecf"),
        ("T4 nrs1", RAW / "zenodo_15097695/extraction_input_files/eureka/{s}_nirspec_T4_nrs1.ecf"),
        ("T4 nrs2", RAW / "zenodo_15097695/extraction_input_files/eureka/{s}_nirspec_T4_nrs2.ecf"),
    ],
    "NIRCam": [
        ("W39 F322W2", PUBLIC / "ERS_NIRCam/ecf/{s}_nircam_wasp39b.ecf"),
        ("W80 F322W2", RAW / "zenodo_8264964/{s}_WASP80b_transit_F322W2.ecf"),
    ],
}
RECIPE_FILES["G395M"] = RECIPE_FILES["G395H"]  # G395M has no published Eureka! recipe: it follows the G395H one
# The modes of the transit-timing study's visits that compare_settings.mode_of names.
TTV_MODE = {"G395H": "NIRSpec G395H", "G395M": "NIRSpec G395M", "PRISM": "NIRSpec PRISM", "NIRCam": "NIRCam grism"}
TTV_SUFFIX = {"SOSS": "NIRISS", "MIRI": "MIRI"}


def load_compare_settings():
    """Return the module that reads the public control files (one parser for both scripts)."""
    spec = importlib.util.spec_from_file_location("compare_settings", PUBLIC / "compare_settings.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def eureka_defaults(stage: int) -> dict[str, dict[str, str]]:
    """Return {key: {function: default}} from every `self.key = getattr(self, 'key', default)` of one stage."""
    import eureka

    tree = ast.parse((pathlib.Path(eureka.__file__).parent / META[stage]).read_text())
    found: dict[str, dict[str, str]] = collections.defaultdict(dict)
    for func in ast.walk(tree):
        if not isinstance(func, ast.FunctionDef):
            continue
        for node in ast.walk(func):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == "getattr"
                and len(node.args) == 3
                and isinstance(node.args[1], ast.Constant)
            ):
                found[node.args[1].value].setdefault(func.name, ast.unparse(node.args[2]))
    return found


def default_for(mode: str, by_func: dict[str, str]) -> str | None:
    """Return the default that applies to `mode`, or None when the setting belongs to another instrument only."""
    own = INSTRUMENT_DEFAULTS[mode]
    if own in by_func:
        return by_func[own]
    general = [v for f, v in by_func.items() if not any(name in f for name in OTHER_INSTRUMENTS)]
    return general[0] if general else None


def read_control(path: pathlib.Path) -> dict[str, str]:
    """Return the settings of one control file, with quotes and the spaces inside lists removed from the values."""
    settings = {}
    for line in path.read_text(errors="replace").splitlines():
        body = line.split("#", 1)[0].strip()
        if body:
            key, *value = body.split(None, 1)
            settings[key] = "".join(value).replace("'", "").replace('"', "").replace(", ", ",").strip()
    return settings


def recipe_values(mode: str, stage: int) -> collections.Counter:
    """Return Counter of (key, value) over the published control files this survey follows."""
    counts: collections.Counter = collections.Counter()
    for _label, pattern in RECIPE_FILES.get(mode, []):
        path = pathlib.Path(str(pattern).format(s=f"S{stage}"))
        if path.exists():
            counts.update(read_control(path).items())
    return counts


def other_values(cs, mode: str, stage: int) -> collections.Counter:
    """Return Counter of (key, value) over the transit-timing study's control files of one mode and stage."""
    counts: collections.Counter = collections.Counter()
    seen = set()
    for obs in sorted(p for p in (PUBLIC / "TTV_JWST_paper" / "LC" / "data").glob("*/*") if p.is_dir()):
        files = sorted(obs.rglob("*.ecf"))
        visit = f"{obs.parent.name}/{obs.name}"
        if obs.name.startswith("NRS"):  # a planet folder with detector folders directly under it
            visit, files = obs.parent.name, sorted(obs.parent.rglob("*.ecf"))
        if visit.endswith(("NIRISS", "MIRI")):
            this = mode if visit.endswith(TTV_SUFFIX.get(mode, "none")) else ""
        else:
            this = mode if cs.mode_of(visit, files) == TTV_MODE.get(mode) else ""
        if this != mode or visit in seen:
            continue
        seen.add(visit)
        stage_files = [p for p in files if p.name.startswith(f"S{stage}_")]
        if stage_files:
            counts.update(read_control(stage_files[0]).items())
    return counts


def template_values(mode: str, stage: int) -> dict[str, str] | None:
    """Return this survey's template of one mode and stage, or None when the mode has no template yet."""
    for path in (TEMPLATES / mode / f"S{stage}.ecf", TEMPLATES / f"S{stage}.ecf"):
        if path.exists() and (path.parent.name == mode or mode in ("G395H", "G395M")):
            return read_control(path)
    return None


def clean(value: str | None) -> str | None:
    """Return a default or a value in the form `read_control` gives, so the two compare equal."""
    return None if value is None else value.replace("'", "").replace('"', "").replace(", ", ",").strip()


def status_of(
    ours: str | None,
    default: str | None,
    recipe: list[tuple[str, int]],
    other: list[tuple[str, int]],
    has_template: bool,
) -> str:
    """Work out a status from the template value, Eureka!'s default and the public values."""
    if not has_template:
        return "open: no template for this mode yet"
    public, whose = (recipe, "recipe") if recipe else (other, "other public")
    agreed = public[0][0] if len(public) == 1 else None
    value = ours if ours is not None else default
    if ours is not None and "$" in ours:
        return "open: set per visit in targets.toml"
    if value is None:
        return "open: unset, and Eureka! has no default" if public else "settled: unset everywhere"
    if agreed is not None:
        return f"settled: equals every {whose} file" if value == agreed else f"open: differs from every {whose} file"
    if public:
        return f"open: the {whose} files disagree"
    return "settled: Eureka! default" if value == default else "open: no public file has this setting"


def main() -> None:
    """Build choice_register.csv and docs/records/open_choices.md from the control files and the hand-written rows."""
    cs = load_compare_settings()
    decisions = {}
    with open(HERE / "decisions.csv", newline="") as f:
        for n, row in enumerate(csv.DictReader(f)):
            row["line"] = n
            for mode in MODES if row["mode"] == "all" else row["mode"].split("+"):
                decisions[(mode, row["stage"], row["key"])] = row
    rows = []
    used = set()  # decision lines that matched a setting in at least one of their modes
    for mode in MODES:
        for stage in STAGES:
            defaults = eureka_defaults(stage)
            ours = template_values(mode, stage)
            recipe, other = collections.defaultdict(list), collections.defaultdict(list)
            for (key, value), n in recipe_values(mode, stage).most_common():
                recipe[key].append((value, n))
            for (key, value), n in other_values(cs, mode, stage).most_common():
                other[key].append((value, n))
            for key in sorted(set(defaults) | set(ours or {}) | set(recipe) | set(other)):
                default = clean(default_for(mode, defaults[key])) if key in defaults else None
                if (
                    key in defaults
                    and default is None
                    and key not in (ours or {})
                    and key not in recipe
                    and key not in other
                ):
                    continue  # a setting of another instrument only
                mine = (ours or {}).get(key)
                row = {
                    "mode": mode,
                    "stage": f"S{stage}",
                    "key": key,
                    "eureka_default": default or "",
                    "ours": mine if mine is not None else "",
                    "source": "",
                    "closing_test": "",
                    "note": "",
                    "recipe_files": "; ".join(f"{v} x{n}" for v, n in recipe[key]),
                    "other_files": "; ".join(f"{v} x{n}" for v, n in other[key]),
                }
                if key.startswith(HOUSEKEEPING):
                    row["status"] = "housekeeping"
                else:
                    row["status"] = status_of(mine, default, recipe[key], other[key], ours is not None)
                decided = decisions.get((mode, f"S{stage}", key))
                if decided:
                    used.add(decided["line"])
                    row.update({k: decided[k] for k in ("status", "source", "closing_test", "note")})
                rows.append(row)
    with open(HERE / "outside_choices.csv", newline="") as f:
        for row in csv.DictReader(f):
            for mode in MODES if row["mode"] == "all" else row["mode"].split("+"):
                rows.append(
                    {
                        "mode": mode,
                        "stage": row["group"],
                        "key": row["choice"],
                        "eureka_default": "",
                        "ours": row["ours"],
                        "recipe_files": row["field"],
                        "other_files": "",
                        "status": row["status"],
                        "source": row["source"],
                        "closing_test": row["closing_test"],
                        "note": row["note"],
                    }
                )
    unused = sorted({(d["mode"], d["stage"], d["key"]) for d in decisions.values() if d["line"] not in used})
    if unused:
        raise SystemExit(f"decisions.csv has rows that match no setting: {unused[:10]}")
    fields = [
        "mode",
        "stage",
        "key",
        "eureka_default",
        "ours",
        "recipe_files",
        "other_files",
        "status",
        "source",
        "closing_test",
        "note",
    ]
    with open(HERE / "choice_register.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    lines = [
        "# Open reduction choices",
        "",
        "Written by `build_register.py` from `choice_register.csv`. A mode's runs start when it has no row here.",
        "",
    ]
    for mode in MODES:
        mine = [r for r in rows if r["mode"] == mode]
        open_rows = [r for r in mine if r["status"].startswith("open")]
        kinds = collections.Counter(r["status"].split(":")[0] for r in mine)
        lines += [
            f"## {mode}",
            "",
            f"- {len(mine)} rows: " + ", ".join(f"{n} {k}" for k, n in sorted(kinds.items())),
            "",
        ]
        untemplated = [r for r in open_rows if r["status"] == "open: no template for this mode yet"]
        if untemplated:
            lines.append(f"- {len(untemplated)} control-file settings wait for this mode's template.")
        for r in (r for r in open_rows if r not in untemplated):
            lines.append(
                f"- {r['stage']} `{r['key']}`: ours `{r['ours']}`, default `{r['eureka_default']}`, recipe "
                f"`{r['recipe_files']}`, other `{r['other_files']}`. {r['status']}. {r['note']}".rstrip()
            )
        lines.append("")
    (HERE.parents[2] / "docs" / "records" / "open_choices.md").write_text("\n".join(lines))
    print(
        f"{len(rows)} rows; open: "
        + ", ".join(f"{m} {sum(r['status'].startswith('open') for r in rows if r['mode'] == m)}" for m in MODES)
    )


if __name__ == "__main__":
    sys.exit(main())
