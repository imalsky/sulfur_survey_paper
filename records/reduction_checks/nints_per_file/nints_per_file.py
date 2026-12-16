"""Integrations per raw segment file for the survey's JWST visits, from MAST instrument keywords (metadata only)."""

import csv
import os
import json
import sys
import time

import requests

URL = "https://mast.stsci.edu/api/v0/invoke"
TIMEOUT_S = 60
RETRIES = 3
HEADERS = {"User-Agent": "python-requests nints-lookup"}
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
COLUMNS = (
    "filename,productLevel,detector,exp_type,nints,intstart,intend,ngroups,numdthpt,program,observtn,filter,subarray"
)
SERVICE = {
    "nirspec": "Mast.Jwst.Filtered.Nirspec",
    "nircam": "Mast.Jwst.Filtered.Nircam",
    "niriss": "Mast.Jwst.Filtered.Niriss",
    "miri": "Mast.Jwst.Filtered.Miri",
}
PRODUCTS = {"ramp.fits", "rateints.fits", "calints.fits", "x1dints.fits"}
TS_EXP = {"NRS_BRIGHTOBJ", "NRC_TSGRISM", "NIS_SOSS", "MIR_LRS-SLITLESS"}

# planet, program, obs, instrument, mode label
VISITS = [
    ("WASP-39b", 1366, 2, "nircam", "NIRCam F322W2"),
    ("WASP-39b", 1366, 3, "nirspec", "NIRSpec G395H"),
    ("WASP-39b", 1366, 4, "nirspec", "NIRSpec PRISM"),
    ("WASP-39b", 1366, 1, "niriss", "NIRISS SOSS"),
    ("WASP-39b", 2783, 1, "miri", "MIRI LRS"),
    ("WASP-94Ab", 3154, 1, "nirspec", "NIRSpec G395H"),
    ("WASP-94Ab", 5924, 4, "niriss", "NIRISS SOSS"),
    ("HD 209458b", 1274, 2, "nircam", "NIRCam F322W2"),
    ("HD 209458b", 1274, 3, "nircam", "NIRCam F444W"),
    ("HD 209458b", 2667, 51, "miri", "MIRI LRS"),
    ("HAT-P-26b", 1312, 3, "nirspec", "NIRSpec G395H"),
    ("HD 189733b", 1633, 4, "nircam", "NIRCam F322W2"),
    ("HD 189733b", 1633, 5, "nircam", "NIRCam F444W"),
    ("HAT-P-12b", 1281, 2, "nirspec", "NIRSpec G395M"),
    ("HAT-P-12b", 1281, 3, "niriss", "NIRISS SOSS"),
    ("HAT-P-12b", 1281, 1, "miri", "MIRI LRS"),
    ("WASP-15b", 3838, 4, "nirspec", "NIRSpec G395H"),
    ("HAT-P-30b", 3838, 5, "nirspec", "NIRSpec G395H"),
    ("WASP-166b", 2062, 3, "nirspec", "NIRSpec G395M"),
    ("WASP-166b", 2062, 4, "niriss", "NIRISS SOSS"),
    ("WASP-96b", 4082, 1, "nirspec", "NIRSpec G395H"),
    ("WASP-96b", 2734, 2, "niriss", "NIRISS SOSS"),
    ("Kepler-12b", 3969, 1, "nirspec", "NIRSpec PRISM"),
    ("Kepler-12b", 3969, 5, "nirspec", "NIRSpec PRISM"),
    ("TOI-1130b", 3385, 2, "nirspec", "NIRSpec G395H"),
    ("TOI-1130b", 3385, 4, "niriss", "NIRISS SOSS"),
    ("NGTS-2b", 3838, 3, "nirspec", "NIRSpec G395H"),
    ("HAT-P-1b", 5924, 8, "nirspec", "NIRSpec G395H"),
    ("WASP-80b", 1185, 2, "nircam", "NIRCam F322W2"),
    ("WASP-80b", 1185, 103, "nircam", "NIRCam F444W"),
    ("WASP-80b", 1177, 1, "miri", "MIRI LRS"),
]


def query(instrument: str, program: int, obs: int) -> list[dict]:
    """Rows of the MAST keyword service for one program and observation.

    Each program and observation number is tried zero-padded, as MAST stores it, and as a plain number.
    """
    params = {
        "columns": COLUMNS,
        "filters": [
            {"paramName": "program", "values": [f"{program:05d}", str(program)]},
            {"paramName": "observtn", "values": [f"{obs:03d}", str(obs)]},
        ],
    }
    req = {"service": SERVICE[instrument], "params": params, "format": "json", "pagesize": 5000, "page": 1}
    last = None
    for attempt in range(RETRIES + 1):
        try:
            r = requests.post(URL, data={"request": json.dumps(req)}, headers=HEADERS, timeout=TIMEOUT_S)
            r.raise_for_status()
            out = r.json()
            if out.get("status") == "ERROR":
                raise RuntimeError(out.get("msg"))
            return out["data"]
        except Exception as e:  # recorded below, then retried
            last = e
            print(f"  retry {attempt + 1}: {e}", file=sys.stderr)
            time.sleep(3)
    raise SystemExit(f"MAST query failed for {instrument} {program}/{obs}: {last}")


def segment_table(data: list[dict], instrument: str) -> dict[tuple[str, str], dict]:
    """Time-series science segments keyed by (exposure-segment name, detector).

    The keyword service holds no level 1b rows. Each uncal file has the same segment as its _ramp, _rateints,
    _calints and _x1dints products, which carry the same INTSTART and INTEND, so those rows stand in for it.
    The per-product values must agree; a disagreement stops the script.
    """
    seg: dict[tuple[str, str], dict] = {}
    for d in data:
        name = str(d["filename"])
        suffix = name.rsplit("_", 1)[-1]
        if d["exp_type"] not in TS_EXP or str(d["productLevel"]) not in ("2a", "2b") or suffix not in PRODUCTS:
            continue
        det = str(d["detector"])
        if instrument == "nircam" and not det.upper().endswith("LONG"):
            continue
        key = (name.split("_" + det.lower() + "_")[0], det)
        vals = (int(d["intstart"]), int(d["intend"]), int(d["nints"]), str(d["ngroups"]), str(d["filter"]))
        if key in seg and seg[key]["vals"] != vals:
            raise SystemExit(f"products of {key} disagree: {seg[key]['vals']} vs {vals} ({name})")
        seg.setdefault(key, {"vals": vals, "products": set()})["products"].add(suffix)
    return seg


def main() -> None:
    """Query every visit and write nints_per_file.csv beside this script; `probe` lists product types instead."""
    probe = len(sys.argv) > 1 and sys.argv[1] == "probe"
    rows_out = []
    for planet, prog, obs, inst, mode in VISITS:
        data = query(inst, prog, obs)
        if probe:
            from collections import Counter

            print(planet, prog, obs, inst, len(data))
            c = Counter((d["productLevel"], d["exp_type"], d["detector"], d["filename"].split("_")[-1]) for d in data)
            for k, v in sorted(c.items(), key=str):
                print("  ", k, v)
            continue
        seg = segment_table(data, inst)
        dets = sorted({k[1] for k in seg})
        # NIRSpec NRS1 and NRS2 hold the same integrations: count on the first detector, check the second
        per_det = {d: sorted((k[0], v["vals"]) for k, v in seg.items() if k[1] == d) for d in dets}
        counts = {d: [v[1] - v[0] + 1 for _, v in per_det[d]] for d in dets}
        first = dets[0]
        for d in dets[1:]:
            if sorted(counts[d]) != sorted(counts[first]):
                print(f"  NOTE {planet} {prog}/{obs}: {d} segments {counts[d]} differ from {first} {counts[first]}")
        # NIRISS also has a short F277W or 1-integration exposure beside the CLEAR science one: keep the exposure
        # with most integrations and list the others. Other modes keep every exposure (TOI-1130b 3385/2 has three).
        exposures: dict[str, list[tuple[str, tuple]]] = {}
        for k, v in per_det[first]:
            exposures.setdefault(k.split("-seg")[0], []).append((k, v))
        extra = []
        if inst == "niriss":
            science = max(exposures, key=lambda e: sum(v[1] - v[0] + 1 for _, v in exposures[e]))
            extra = [
                f"{e.split('_', 1)[1]} {exposures[e][0][1][4]}: "
                + "/".join(str(v[1] - v[0] + 1) for _, v in exposures[e])
                for e in sorted(exposures)
                if e != science
            ]
            per_det[first] = exposures[science]
            counts[first] = [v[1] - v[0] + 1 for _, v in per_det[first]]
        n_per = counts[first]
        total_nints = sorted({v[2] for _, v in per_det[first]})
        n_exp = len(exposures) - len(extra)
        ngr = sorted({v[3] for _, v in per_det[first]})
        rows_out.append(
            [
                planet,
                prog,
                obs,
                mode,
                "+".join(dets),
                "/".join(ngr),
                sum(n_per),
                len(n_per),
                "/".join(map(str, n_per)),
                "/".join(map(str, total_nints)),
                "; ".join(extra),
                n_exp,
            ]
        )
        print(rows_out[-1], flush=True)
    if not probe:
        with open(f"{OUT_DIR}/nints_per_file.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(
                [
                    "planet",
                    "program",
                    "obs",
                    "mode",
                    "detectors",
                    "ngroups",
                    "total_integrations",
                    "n_segment_files",
                    "integrations_per_file",
                    "nints_keyword_per_exposure",
                    "excluded_extra_exposures",
                    "n_exposures_kept",
                ]
            )
            w.writerows(rows_out)


main()
