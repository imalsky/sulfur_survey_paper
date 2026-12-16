"""Make the pilot's Eureka! control templates from the Eureka! 1.4 SOSS demo files, and the table of changes.

usage: make_templates.py
Each change is one (stage, key, value, source) row. A key that is not in the demo file is appended. Values in
$name form are filled per visit, order and grid by pilot.py; path keys are not listed as changes.
"""

import csv
from pathlib import Path

DEMO = Path("/home/imalsky/tmp/eureka_src/Eureka-1.4/demos/JWST")
HERE = Path(__file__).resolve().parent
OUT = HERE / "templates"

AUDIT = "notes.md (Outside reviews)"
PATHS = {"topdir": "$topdir", "inputdir": "$inputdir", "outputdir": "$outputdir"}

CHANGES = {
    ("S1", "S1_nirx_template.ecf"): [
        (
            "maximum_cores",
            "'4'",
            "machine rule: CPUs 60-63 only ('half' would start 64 workers); not a science setting",
        ),
        ("ncpu", "4", "machine rule; unused with grouplevel_bg False"),
        (
            "grouplevel_bg",
            "False",
            f"{AUDIT} 7.1 and 8.1 (Mukherjee et al. 2025 omit it; the generic NIRx group "
            "background is not the published SOSS scaled-template 1/f correction); survey "
            "S1 template comment: not supported for NIRISS",
        ),
        ("masktrace", "False", f"{AUDIT} 8.1: inactive with grouplevel_bg False"),
    ],
    ("S2", "S2_niriss_soss_template.ecf"): [],
    ("S3", "S3_niriss_soss_template.ecf"): [
        ("ncpu", "4", "machine rule; not a science setting"),
        ("p7thresh", "60", f"{AUDIT} 8.1; methods.md Light curves (survey value from the HAT-P-30b control files)"),
    ],
    ("S4", "S4_template.ecf"): [
        ("nspecchan", "None", "bins come from wave_input (published edges)"),
        ("s4_order", "$order", "one Stage 4 run per order (Stevenson et al. 2025; Carter et al. 2024)"),
        ("wave_min", "$wave_min", "lowest edge of the published grid of this order"),
        ("wave_max", "$wave_max", "highest edge of the published grid of this order"),
        ("wave_input", "$wave_input", "published bin edges, so the comparison is bin for bin"),
        ("mad_sigma", "15", f"{AUDIT} 8.1 (survey value)"),
        ("mad_box_width", "20", f"{AUDIT} 8.1 (survey value)"),
        ("recordDrift", "True", f"{AUDIT} 8.1; Carter et al. 2024 public R100 Stage 4 control file"),
        ("sigma", "5", f"{AUDIT} 8.1; Carter et al. 2024 public R100 Stage 4 control file"),
        ("box_width", "10", f"{AUDIT} 8.1; Carter et al. 2024 public R100 Stage 4 control file"),
        (
            "compute_ld",
            "False",
            f"{AUDIT} 8.4: Eureka! 1.4 generate_LD builds each bin from wave_low[i] to "
            "wave_low[i+1], wrong for grids with gaps (CM24 order 1 has 10 gaps, order 2 one, "
            "Feinstein grid many); ld.py computes ExoTiC-LD on the exact edges instead",
        ),
        ("metallicity", "$feh", "host [Fe/H], targets.toml (unused with compute_ld False; kept for the record)"),
        ("teff", "$teff", "host Teff, targets.toml"),
        ("logg", "$logg", "host logg, targets.toml"),
        (
            "exotic_ld_direc",
            "/scratch/imalsky/soss_pilot/exotic_ld_data/",
            "copy of the survey Stagger grid plus the SOSS throughputs",
        ),
    ],
    ("S5", "S5_template.ecf"): [
        ("ncpu", "1", "one process per chunk of channels, 4 chunks on CPUs 60-63; not a science setting"),
        ("manual_clip", "None", f"{AUDIT} 8.4: no universal initial trim (survey convention)"),
        ("fit_par", "$fit_par", "the rendered parameter file"),
        ("fit_method", "[emcee]", "survey driver; methods.md Light curves (BOWIE-ALIGN, Claringbold et al. 2026)"),
        ("use_generate_ld", "None", "limb darkening read from ld_file (ld.py, ExoTiC-LD Stagger on exact edges)"),
        ("ld_file", "$ld_file", "ld.py output, one row (u1 u2) per channel"),
        ("ld_file_white", "$ld_file_white", "ld.py output for the white-light range"),
        ("lsq_tol", "1e-6", "survey driver S5 template"),
        ("run_nsteps", "$nsteps", "survey driver: 3000 (or shorter where stated)"),
        ("run_nwalkers", "$nwalkers", "survey driver: 50"),
        ("run_nburn", "$nburn", "survey driver: 1000 (or shorter where stated)"),
        ("isplots_S5", "1", "fewer figures, to save time; not a science setting"),
        ("skip_channels", "$skip_channels", "channels split over 4 processes, as the survey driver does"),
    ],
}

# templates/S5.epf is written by hand from S5_fit_par_template.epf; these rows are its differences.
EPF_ROWS = [
    ("EPF", "rp", "free, N(catalogue Rp/R*, 0.01), start at the white value", "survey driver S5.epf"),
    ("EPF", "per", "fixed at the catalogue period", f"{AUDIT} 8.4; survey driver"),
    (
        "EPF",
        "t0",
        "white: free, U(data span less T14/4 at each end); channels: fixed at the white value",
        f"{AUDIT} 8.4; survey driver",
    ),
    ("EPF", "inc", "white: free, U(75, 90) deg; channels: fixed at the white value", f"{AUDIT} 8.4; survey driver"),
    (
        "EPF",
        "a",
        "white: free, U(0.6, 1.4) x catalogue a/R*; channels: fixed at the white value",
        f"{AUDIT} 8.4; survey driver",
    ),
    ("EPF", "limb_dark", "quadratic", f"{AUDIT} 8.4; survey driver"),
    (
        "EPF",
        "u1 u2",
        "fixed (ExoTiC-LD Stagger, ld.py)",
        f"{AUDIT} 8.4; methods.md: limb darkening fixed from 3D models",
    ),
    ("EPF", "c0", "free, N(1, 0.05)", "demo value; survey driver"),
    ("EPF", "c1", "free, N(0, 0.01)", "demo value; survey driver"),
    ("EPF", "scatter_mult", "free, N(1.1, 1)", "survey driver S5.epf (demo: U(0.8, 10))"),
]


def edit(text: str, changes: list) -> str:
    """Set each changed key (and the path keys) in a demo control file's text, appending keys it lacks."""
    lines = text.splitlines()
    for key, value, _ in changes + [(k, v, "") for k, v in PATHS.items()]:
        hit = [i for i, line in enumerate(lines) if line.split() and line.split()[0] == key]
        if len(hit) > 1:
            raise ValueError(f"{key} appears {len(hit)} times")
        if hit:
            parts = lines[hit[0]].split("#", 1)
            comment = "  #" + parts[1] if len(parts) == 2 else ""
            lines[hit[0]] = f"{key:<20}{value}{comment}"
        else:
            lines.append(f"{key:<20}{value}")
    return "\n".join(lines) + "\n"


def main() -> None:
    """Write one edited control template per stage and the settings_changed.csv table."""
    OUT.mkdir(exist_ok=True)
    rows = []
    for (stage, demo), changes in CHANGES.items():
        text = edit((DEMO / demo).read_text(), changes)
        (OUT / f"{stage}.ecf").write_text(text)
        rows += [(stage, k, v, s) for k, v, s in changes]
    rows += EPF_ROWS
    with open(HERE / "settings_changed.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stage", "key", "value", "source"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
