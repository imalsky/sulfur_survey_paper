"""Print the baseline settings of the public Eureka! control files of the survey's visits.

For each (visit, record, folder) below, every S*.ecf and *.epf in the folder (and its NRS1/NRS2 subfolders) is read,
and for ZIP_SOURCES the members of the archive, unpacked in memory only. These lines are printed with file and line
number: the Stage 5 model list (`run_myfuncs`), `manual_clip`, `fit_par`, the Stage 4 `nspecchan` (1: white light
only), the exponential-ramp parameters (`r0`-`r9`; Eureka! `expramp` is 1 + r0 exp(-r1 t), t in days), higher
polynomial terms (`c2`-`c9`) and `h*` terms. A ramp counts only where `expramp` is in `run_myfuncs` and `r0` is not
fixed. An epf prior reads: value, type, then (mean, sd) for N or (lower, upper) for U. The table `ramp_by_paper.csv`
beside this script cites these lines; its paper rows come from reading the papers.

Run from the paper folder: <eureka python> -I records/planet_selection/ramp_by_paper/parse_control_files.py
"""

import re
import zipfile
from pathlib import Path

RAW = Path("records/published_spectra/raw")
PCF = Path("records/reduction_recipe_notes/public_control_files")
TTV = PCF / "TTV_JWST_paper/LC/data"
W166 = RAW / "zenodo_14503925/unpacked/Zenodo_WASP-166b_(202504xx)/2._Data_Reduction/2.2._NIRSpec"
W80 = RAW / "zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults"
W107 = RAW / "zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults"
GJ3470 = RAW / "zenodo_10779292_GJ3470b_NIRCam/unpacked/FinalECFs/FinalECFs"

# (visit = targets.toml table, record, folder)
SOURCES = [
    ("WASP-39b", "Wu et al. (ExoEcho III) white light", TTV / "wasp-39b/1366o3-NIRSpec"),
    ("HAT-P-26b", "Wu et al. (ExoEcho III) white light", TTV / "hat-p-26b/1312o3-NIRSpec"),
    (
        "HAT-P-30b",
        "Claringbold et al. 2026, Zenodo 18682265",
        RAW / "zenodo_18682265/unpacked/eureka/Eureka_extraction_files",
    ),
    (
        "WASP-15b",
        "Kirk et al. 2025, Zenodo 14779026 Eureka_r1",
        RAW / "zenodo_14779026/extraction_input_files/Eureka_r1/Eureka_WASP-15b_control_files",
    ),
    (
        "WASP-15b",
        "Kirk et al. 2025, Zenodo 14779026 Eureka_r2",
        RAW / "zenodo_14779026/extraction_input_files/Eureka_r2",
    ),
    ("WASP-15b", "Wu et al. (ExoEcho III) white light", TTV / "wasp-15b"),
    ("NGTS-2b", "Wu et al. (ExoEcho III) white light", TTV / "ngts-2b/3838o3-NIRSpec"),
    ("WASP-107b_G395H", "Wu et al. (ExoEcho III) white light", TTV / "wasp-107b/1224o3-NIRSpec"),
    ("HAT-P-12b", "Wu et al. (ExoEcho III) white light", TTV / "hat-p-12b/1281o2-NIRSpec"),
    (
        "WASP-166b",
        "Mayo et al. 2025, Zenodo 14503925 R=100",
        W166 / "2.2.2._R=100/2.2.2.1._Eureka_control_files/S2_thru_S6_v79",
    ),
    (
        "WASP-166b",
        "Mayo et al. 2025, Zenodo 14503925 0.018 um",
        W166 / "2.2.3._Constant_width_(0.01797_mic)_bins/2.2.3.1._Eureka_control_files/S2_thru_S6_v81",
    ),
    (
        "WASP-166b",
        "Mayo et al. 2025, Zenodo 14503925 2.2 pix",
        W166 / "2.2.4._High_Res_(2.2_pix)/2.2.4.1._Eureka_control_files/S2_thru_S6_v59_example",
    ),
    ("WASP-166b", "Wu et al. (ExoEcho III) white light", TTV / "wasp-166b/2062o3-NIRSpec"),
    ("WASP-39b_F322W2", "Ahrer et al. 2023, ERS_NIRCam GitHub", PCF / "ERS_NIRCam/ecf"),
    ("WASP-39b_F322W2", "Wu et al. (ExoEcho III) white light", TTV / "wasp-39b/1366o2-NIRCam"),
    ("HD189733b_F322W2", "Wu et al. (ExoEcho III) white light", TTV / "hd-189733b/1633o4-NIRCam"),
    ("HD189733b_F444W", "Wu et al. (ExoEcho III) white light", TTV / "hd-189733b/1633o5-NIRCam"),
    ("WASP-80b_F322W2", "Bell et al. 2023, Zenodo 8264964", RAW / "zenodo_8264964"),
    ("WASP-80b_F322W2", "Triantafillides et al. 2026, Zenodo 25105532", W80 / "F322W2_ECFs"),
    ("WASP-80b_F322W2", "Wu et al. (ExoEcho III) white light", TTV / "wasp-80b/1185o2-NIRCam"),
    ("WASP-80b_F444W", "Triantafillides et al. 2026, Zenodo 25105532", W80 / "F444W_ECFs"),
    ("WASP-80b_F444W", "Triantafillides et al. 2026, Zenodo 25105532 broadband", W80 / "F444W_ECFs/broadband"),
    ("WASP-80b_F444W", "Wu et al. (ExoEcho III) white light", TTV / "wasp-80b/1185o103-NIRCam"),
    ("WASP-107b_F322W2", "Welbanks et al. 2024, Zenodo 10780449", W107 / "NIRCam_F322W2_ECFs"),
    ("WASP-107b_F322W2", "Wu et al. (ExoEcho III) white light", TTV / "wasp-107b/1185o8-NIRCam"),
    ("WASP-107b_F444W", "Welbanks et al. 2024, Zenodo 10780449", W107 / "NIRCam_F444W_ECFs"),
    ("WASP-107b_F444W", "Wu et al. (ExoEcho III) white light", TTV / "wasp-107b/1185o9-NIRCam"),
    ("GJ3470b_F322W2", "Beatty et al. 2024, Zenodo 10779292 (Eureka!)", GJ3470 / "F322W2"),
    ("GJ3470b_F322W2", "Wu et al. (ExoEcho III) white light", TTV / "gj-3470b/1185o16-NIRCam"),
    ("GJ3470b_F444W", "Beatty et al. 2024, Zenodo 10779292 (Eureka!)", GJ3470 / "F444W"),
    ("GJ3470b_F444W", "Wu et al. (ExoEcho III) white light", TTV / "gj-3470b/1185o17-NIRCam"),
    (
        "WASP-39b_MIRI_LRS",
        "Powell et al. 2024, Zenodo 10055845",
        RAW / "zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Eureka!_ECF_files",
    ),
    ("WASP-39b_MIRI_LRS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-39b/2783o1-MIRI"),
    ("HAT-P-12b_MIRI_LRS", "Wu et al. (ExoEcho III) white light", TTV / "hat-p-12b/1281o1-MIRI"),
    ("WASP-80b_MIRI_LRS", "Triantafillides et al. 2026, Zenodo 25105532", W80 / "LRS_ECFs"),
    ("WASP-80b_MIRI_LRS", "Triantafillides et al. 2026, Zenodo 25105532 broadband", W80 / "LRS_ECFs/broadband"),
    ("WASP-80b_MIRI_LRS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-80b/1177o1-MIRI"),
    ("WASP-107b_MIRI_LRS", "Welbanks et al. 2024, Zenodo 10780449", W107 / "MIRI_LRS_ECFs"),
    ("WASP-107b_MIRI_LRS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-107b/1280o1-MIRI"),
    ("HAT-P-12b_SOSS", "Wu et al. (ExoEcho III) white light", TTV / "hat-p-12b/1281o3-NIRISS"),
    ("WASP-39b_SOSS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-39b/1366o1-NIRISS"),
    ("WASP-166b_SOSS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-166b/2062o4-NIRISS"),
    ("WASP-96b_SOSS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-96b/2734o2-NIRISS"),
    ("WASP-107b_SOSS", "Wu et al. (ExoEcho III) white light", TTV / "wasp-107b/1201o8-NIRISS"),
]

# Records whose control files are only in the downloaded archive (read in place, not unpacked):
# (visit, record, archive, member-path prefix)
ZIP_SOURCES = [
    (
        "WASP-166b_SOSS",
        "Mayo et al. 2025, Zenodo 14503925 NIRISS",
        RAW / "zenodo_14503925/Zenodo_WASP-166b.zip",
        "Zenodo_WASP-166b_(202504xx)/2._Data_Reduction/2.1._NIRISS/",
    ),
]

KEY = re.compile(r"^\s*(run_myfuncs|manual_clip|fit_par|nspecchan|r[0-9]|c[2-9]|h[0-9])\s")


def show(name: str, text: str) -> None:
    for n, line in enumerate(text.split("\n"), 1):
        if KEY.match(line):
            print(f"   {name}:{n}: {line.split('#')[0].strip()}")


def main() -> None:
    for visit, record, folder in SOURCES:
        print(f"== {visit} | {record} | {folder}")
        if not folder.is_dir():
            print("   MISSING folder")
            continue
        files = sorted(
            p
            for p in folder.rglob("*")
            if p.suffix in (".ecf", ".epf")
            and not p.name.startswith("._")
            and (p.parent == folder or p.parent.name.upper() in ("NRS1", "NRS2"))
        )
        for path in files:
            show(str(path.relative_to(folder)), path.read_text(errors="replace"))
    for visit, record, archive, prefix in ZIP_SOURCES:
        print(f"== {visit} | {record} | {archive} : {prefix}")
        with zipfile.ZipFile(archive) as z:
            for name in sorted(z.namelist()):
                if name.startswith(prefix) and name.endswith((".ecf", ".epf")):
                    show(name[len(prefix) :], z.read(name).decode(errors="replace"))


if __name__ == "__main__":
    main()
