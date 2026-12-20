"""Check that every survey planet's stellar UV file obeys the MUSCLES rule."""

import csv
import pathlib
import sys

import numpy as np

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
REPO = pathlib.Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
sys.path.insert(0, str(PAPER / "code/retrieval_spec_builder"))
import uv  # noqa: E402

P = PAPER / "records/planet_parameters"
stars = list(csv.DictReader(open(P / "muscles_stars.csv")))
assign = {r["host"]: r for r in csv.DictReader(open(P / "uv_assignment.csv"))}
CASES = {
    "WASP-39": "w39b",
    "HD 209458": "hd209b",
    "HAT-P-26": "hatp26b",
    "HD 189733": "hd189b",
    "HAT-P-12": "hatp12b",
    "WASP-15": "wasp15b",
    "HAT-P-30": "hatp30b",
    "WASP-166": "w166b",
    "WASP-96": "w96b",
    "TOI-1130": "toi1130b",
    "NGTS-2": "ngts2b",
    "HAT-P-1": "hatp1b",
    "WASP-80": "wasp80b",
    "WASP-107": "w107b",
    "GJ 3470": "gj3470b",
}
names = {s["star"] for s in stars}
for host, case in CASES.items():
    a = assign[host]
    teff = float(a["host_teff_K"])
    want = host if host in names else min(stars, key=lambda s: abs(float(s["teff_K"]) - teff))["star"]
    rule = "ok" if want == a["muscles_star"] else f"RULE BROKEN: want {want}"
    fits = P / "downloads/muscles" / pathlib.Path(a["file_path"]).name
    msg = [
        f"{host:10s} Teff {teff:.0f} -> {a['muscles_star']:9s} ({a['own_or_nearest']}, {a['delta_K']} K) rule {rule}",
        f"fits {'ok' if fits.exists() else 'MISSING'}",
    ]
    if case:
        d = REPO / "data/survey" / case
        f = d / f"sflux_{case}_survey.txt"
        yml = (d / f"{case}_survey.yaml").read_text()
        note = next((l for l in yml.splitlines() if l.startswith("# MUSCLES")), "no MUSCLES note")
        cfg_teff = next((l for l in yml.splitlines() if "Teff" in l and "System" in l), "")
        msg.append("note names star" if a["muscles_star"] in note else f"NOTE: {note[:60]}")
        if fits.exists():
            new = uv.muscles_text(str(fits), teff)
            old = f.read_text()
            if new == old:
                msg.append("file identical to the rule's output")
            else:
                A = np.loadtxt(f, comments="#")
                B = np.array([[float(x) for x in l.split()] for l in new.splitlines() if l and not l.startswith("#")])
                same = A.shape == B.shape and np.allclose(A[:, 0], B[:, 0])
                r = (A[:, 1] / B[:, 1])[B[:, 1] > 0] if same else None
                msg.append(
                    f"FILE DIFFERS: ratio {np.nanmin(r):.4f}-{np.nanmax(r):.4f}"
                    if same
                    else f"FILE DIFFERS: shapes {A.shape} {B.shape}"
                )
    else:
        msg.append("no case built yet")
    print(" | ".join(msg))
