"""Prove that 20 JWST visits are public transits of the named planet, and list their raw file sizes.

Metadata only (MAST CAOM and JWST mission tables; no data product is downloaded). Writes visits.csv beside this file.
Run: MPLBACKEND=Agg python -E -s query.py > query.log   (python with astroquery and astropy installed)

Per visit: the science exposure(s) of the program/observation from the MAST JWST table (exposure start and end, groups,
integrations, readout pattern, subarray, release date), the level-3 CAOM rows (obs_id, release), the product list
(uncal, rateints, calints files and sizes), and the transit test against the survey ephemeris
(records/planet_parameters/reduction_params.csv: pl_orbper, pl_tranmid, pl_trandur; TOI-1130 b mid-time measured).
"""

import csv
import pathlib
import time

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import unique, vstack
from astropy.time import Time
from astroquery.mast import MastMissions, Observations

HERE = pathlib.Path(__file__).resolve().parent
REPO = pathlib.Path(__file__).resolve().parents[3]
PARAMS = REPO / "records" / "planet_parameters" / "reduction_params.csv"
TODAY = "2026-12-16"
TODAY_MJD = Time(TODAY).mjd
BJD_MINUS_MJD = 2400000.5
GB = 1e9  # decimal gigabytes
N_TRIES = 4
PAUSE_S = 20
Observations.TIMEOUT = 120

# TOI-1130 b: the Archive mid-time is stale (transit timing variations). The survey's measured mid-transit time of
# visit 3385/2 (code/reduction_pipeline/targets.toml t0_start_bjd, records/planet_selection/all_jwst_visits.py).
MEASURED_T0_BJD = {"TOI-1130 b": 2460543.0656}

# (planet as in reduction_params.csv, mode, program, observation,
#  string that must be in the MAST filter/optical elements)
VISITS = [
    ("WASP-39 b", "NIRCam F322W2", "1366", 2, "F322W2"),
    ("HD 209458 b", "NIRCam F322W2", "1274", 2, "F322W2"),
    ("HD 209458 b", "NIRCam F444W", "1274", 3, "F444W"),
    ("HD 189733 b", "NIRCam F322W2", "1633", 4, "F322W2"),
    ("HD 189733 b", "NIRCam F444W", "1633", 5, "F444W"),
    ("WASP-80 b", "NIRCam F322W2", "1185", 2, "F322W2"),
    ("WASP-80 b", "NIRCam F444W", "1185", 103, "F444W"),
    ("WASP-39 b", "NIRSpec PRISM", "1366", 4, "PRISM"),
    ("Kepler-12 b", "NIRSpec PRISM", "3969", 1, "PRISM"),
    ("Kepler-12 b", "NIRSpec PRISM", "3969", 5, "PRISM"),
    ("WASP-39 b", "MIRI LRS slitless", "2783", 1, "P750L"),
    ("HD 209458 b", "MIRI LRS slitless", "2667", 51, "P750L"),
    ("HAT-P-12 b", "MIRI LRS slitless", "1281", 1, "P750L"),
    ("WASP-80 b", "MIRI LRS slitless", "1177", 1, "P750L"),
    ("WASP-39 b", "NIRISS SOSS", "1366", 1, "GR700XD"),
    ("WASP-96 b", "NIRISS SOSS", "2734", 2, "GR700XD"),
    ("WASP-94 A b", "NIRISS SOSS", "5924", 4, "GR700XD"),
    ("HAT-P-12 b", "NIRISS SOSS", "1281", 3, "GR700XD"),
    ("WASP-166 b", "NIRISS SOSS", "2062", 4, "GR700XD"),
    ("TOI-1130 b", "NIRISS SOSS", "3385", 4, "GR700XD"),
]
SCIENCE_TYPES = {"NRC_TSGRISM", "NRC_TSIMAGE", "NRS_BRIGHTOBJ", "MIR_LRS-SLITLESS", "NIS_SOSS"}
ROW_COLS = [
    "fileSetName",
    "productLevel",
    "exp_type",
    "instrume",
    "detector",
    "filter",
    "opticalElements",
    "subarray",
    "readpatt",
    "ngroups",
    "nints",
    "intstart",
    "intend",
    "exsegnum",
    "exsegtot",
    "date_beg",
    "date_end",
    "expstart",
    "expend",
    "timesys",
    "publicReleaseDate",
    "access",
    "targprop",
    "targ_ra",
    "targ_dec",
    "pi_name",
    "title",
    "obslabel",
    "tsovisit",
    "effexptm",
    "tframe",
    "nframes",
    "nresets",
    "tgroup",
    "visit",
]


def retry(fn, what):
    """Call fn(); MAST fails now and then, so retry up to N_TRIES times with a pause, logging each failure."""
    for k in range(1, N_TRIES + 1):
        try:
            return fn()
        except Exception as e:  # noqa: BLE001 - any MAST/network error is retried, and the failure is logged
            print(f"  RETRY {k}/{N_TRIES} for {what}: {type(e).__name__}: {str(e)[:200]}", flush=True)
            if k == N_TRIES:
                raise
            time.sleep(PAUSE_S * k)


def val(x):
    """Masked or missing value to None, numpy scalar to python."""
    if np.ma.is_masked(x):
        return None
    return x.item() if hasattr(x, "item") else x


def to_bjd(mjd_utc: float, coord: SkyCoord) -> float:
    """BJD_TDB of an MJD(UTC) time at the target, light-travel time from the geocentre (JWST at L2 adds <= 5 s)."""
    t = Time(mjd_utc, format="mjd", scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, u.m))
    return float((t.tdb + t.light_travel_time(coord, "barycentric")).jd)


def overlap_fraction(start: float, end: float, centre: float, dur: float) -> float:
    """Fraction of the interval centre +- dur/2 that lies inside [start, end]."""
    return max(0.0, min(end, centre + dur / 2) - max(start, centre - dur / 2)) / dur


def transit_test(start, end, t0, period, dur):
    """Epoch whose first-to-fourth-contact window overlaps the exposure most (nearest the exposure middle if none)."""
    mid = 0.5 * (start + end)
    n0 = round((mid - t0) / period)
    best = max(
        (overlap_fraction(start, end, t0 + n * period, dur), -abs(t0 + n * period - mid), n)
        for n in range(n0 - 2, n0 + 3)
    )
    frac, _, n = best
    tc = t0 + n * period
    # mid-eclipse (circular orbit) of the nearest epoch, for the HD 209458 b question and as a plain cross-check
    te = tc + period / 2
    efrac = max(overlap_fraction(start, end, te + k * period, dur) for k in (-1, 0, 1))
    shifts = [overlap_fraction(start, end, tc + s / 24, dur) for s in np.linspace(-0.5, 0.5, 21)]
    t1, t4 = tc - dur / 2, tc + dur / 2
    kind = "full" if (start <= t1 and t4 <= end) else "partial" if frac > 0 else "none"
    return dict(
        epoch=int(n),
        tc=tc,
        t1=t1,
        t4=t4,
        frac=frac,
        kind=kind,
        before_h=(t1 - start) * 24,
        after_h=(end - t4) * 24,
        tc_minus_mid_h=(tc - mid) * 24,
        eclipse_frac=efrac,
        frac_min_pm30min=min(shifts),
        phase_mid=(mid - tc) / period,
    )


def science_rows(program: str, obs: int):
    """Level-1b science exposure rows of one observation from the MAST JWST table."""
    m = MastMissions(mission="jwst")
    m.limit = 5000
    t = retry(
        lambda: m.query_criteria(program=program, observtn=str(obs), select_cols=ROW_COLS),
        f"MastMissions {program}/{obs}",
    )
    return t


def level3_rows(program: str, obs: int):
    """Level-3 CAOM rows of one observation."""
    pattern = f"jw0{program}-o{obs:03d}*"
    t = retry(
        lambda: Observations.query_criteria(obs_collection="JWST", proposal_id=program, obs_id=pattern),
        f"CAOM {program}/{obs}",
    )
    return t


def products(l3, program, names):
    """Products of the level-3 rows plus every level-2 CAOM row of the science exposures (the level-3 list can miss
    segments of some exposures).
    """
    parts = [l3]
    for n in names:
        parts.append(
            retry(
                lambda n=n: Observations.query_criteria(obs_collection="JWST", proposal_id=program, obs_id=n + "*"),
                f"CAOM level 2 {n}",
            )
        )
    rows = vstack([x for x in parts if len(x)], metadata_conflicts="silent")
    rows = unique(rows, keys="obsid")
    print(f"  CAOM rows for products: {len(rows)}", flush=True)
    return retry(lambda: Observations.get_product_list(rows), "product list")


def run_visit(planet, mode, program, obs, must_have, params):
    """Query one visit and return its output row (a dict) with the transit test and the flags."""
    print(f"\n=== {planet} {mode} {program}/{obs}", flush=True)
    out = dict(planet=planet, mode=mode, program=program, observation=obs)
    rows = science_rows(program, obs)
    print(f"  mission rows: {len(rows)}", flush=True)
    for r in rows:
        print(
            "   ",
            r["fileSetName"],
            r["productLevel"],
            r["exp_type"],
            r["detector"],
            r["nints"],
            r["ngroups"],
            r["date_beg"],
            r["publicReleaseDate"],
            flush=True,
        )
    flags = []
    sci = [
        r
        for r in rows
        if "1b" in str(r["productLevel"]) and str(r["exp_type"]) in SCIENCE_TYPES and int(r["nints"]) > 1
    ]
    if not sci:
        raise SystemExit(f"no science exposure found for {program}/{obs}")
    if len(sci) > 1:
        flags.append(f"{len(sci)} science exposures")
    names = [str(r["fileSetName"]) for r in sci]
    first = sci[0]
    out["fileset_names"] = ";".join(names)
    out["exp_types"] = ";".join(sorted({str(r["exp_type"]) for r in sci}))
    out["instrument"] = str(first["instrume"])
    out["filter_optical"] = f"{first['filter']}|{first['opticalElements']}"
    if must_have not in f"{first['filter']}|{first['opticalElements']}":
        flags.append(f"expected {must_have} not in filter/optical elements")
    out["subarray"] = ";".join(sorted({str(r["subarray"]) for r in sci}))
    out["readpatt"] = ";".join(sorted({str(r["readpatt"]) for r in sci}))
    out["ngroups"] = ";".join(str(int(r["ngroups"])) for r in sci)
    out["nints"] = ";".join(str(int(r["nints"])) for r in sci)
    out["nints_total"] = sum(int(r["nints"]) for r in sci)
    out["pi"] = str(first["pi_name"])
    out["title"] = str(first["title"])
    out["obslabel"] = str(val(first["obslabel"]))
    out["tsovisit"] = str(first["tsovisit"])
    # exposure window
    start_mjd = min(float(r["expstart"]) for r in sci)
    end_mjd = max(float(r["expend"]) for r in sci)
    out["date_beg_utc"] = min(str(r["date_beg"]) for r in sci)
    out["date_end_utc"] = max(str(r["date_end"]) for r in sci)
    out["exp_start_mjd_utc"] = f"{start_mjd:.6f}"
    out["exp_end_mjd_utc"] = f"{end_mjd:.6f}"
    out["timesys"] = str(first["timesys"])
    out["duration_h"] = f"{(end_mjd - start_mjd) * 24:.3f}"
    out["cadence_s"] = f"{(end_mjd - start_mjd) * 86400 / out['nints_total']:.3f}"
    coord = SkyCoord(float(first["targ_ra"]) * u.deg, float(first["targ_dec"]) * u.deg)
    start_bjd, end_bjd = to_bjd(start_mjd, coord), to_bjd(end_mjd, coord)
    out["exp_start_bjd_tdb"] = f"{start_bjd:.5f}"
    out["exp_end_bjd_tdb"] = f"{end_bjd:.5f}"
    # release / public today
    rel = sorted({str(val(r["publicReleaseDate"])) for r in sci})
    out["release_date_missions"] = ";".join(rel)
    out["access_missions"] = ";".join(sorted({str(r["access"]) for r in sci}))
    # CAOM level 3 rows
    l3 = level3_rows(program, obs)
    out["caom_obs_ids"] = ";".join(str(i) for i in l3["obs_id"])
    out["caom_instrument_filter"] = ";".join(f"{a}/{b}" for a, b in zip(l3["instrument_name"], l3["filters"]))
    out["caom_dataRights"] = ";".join(sorted({str(x) for x in l3["dataRights"]}))
    rel3 = [float(x) for x in l3["t_obs_release"] if not np.ma.is_masked(x)]
    out["caom_release_mjd"] = ";".join(f"{x:.3f}" for x in sorted(set(rel3)))
    out["caom_release_date"] = ";".join(Time(x, format="mjd").iso[:10] for x in sorted(set(rel3)))
    caom_t = [
        (float(a), float(b)) for a, b in zip(l3["t_min"], l3["t_max"]) if not (np.ma.is_masked(a) or np.ma.is_masked(b))
    ]
    out["caom_t_min_mjd"] = f"{min(a for a, _ in caom_t):.6f}" if caom_t else "unknown"
    out["caom_t_max_mjd"] = f"{max(b for _, b in caom_t):.6f}" if caom_t else "unknown"
    all_dates = [rel_s[:10] for rel_s in rel if rel_s != "None"]
    public_m = all(d <= TODAY for d in all_dates) and len(all_dates) > 0 and out["access_missions"] == "PUBLIC"
    public_c = bool(rel3) and max(rel3) <= TODAY_MJD + 1 and out["caom_dataRights"] == "PUBLIC"
    out["public_today"] = "yes" if (public_m and public_c) else "no"
    if public_m != public_c:
        flags.append(f"public status differs: missions table {public_m}, CAOM {public_c}")
    if caom_t:
        d0 = (min(a for a, _ in caom_t) - start_mjd) * 24  # negative: level 3 starts earlier, at the target acquisition
        d1 = (max(b for _, b in caom_t) - end_mjd) * 24
        out["caom_start_minus_exposure_start_h"], out["caom_end_minus_exposure_end_h"] = f"{d0:+.2f}", f"{d1:+.2f}"
        if d0 > 0.25 or abs(d1) > 0.25:
            flags.append(f"CAOM level-3 span differs from the exposure span: start {d0:+.2f} h, end {d1:+.2f} h")
    # products
    pr = products(l3, program, names)
    seen, files = set(), []
    for r in pr:
        f = str(r["productFilename"])
        if f in seen or not f.endswith(".fits"):
            continue
        kind = next((k for k in ("uncal", "rateints", "calints") if f.endswith(f"_{k}.fits")), None)
        if kind is None or not any(f.startswith(n) for n in names):
            continue
        seen.add(f)
        files.append((kind, f, int(r["size"]), str(r["dataRights"])))
    is_nircam = out["instrument"] == "NIRCAM"
    det = lambda f: f.split("_")[-2]  # noqa: E731 - detector name in the file name
    # NIRCam: the grism is on the long-wave detector, the short-wave detectors carry the companion image.
    # NIRSpec PRISM: the spectrum is on NRS1, NRS2 only holds the dark detector. MIRI and NIRISS: one detector.
    primary = (
        (lambda f: det(f).endswith("long"))
        if is_nircam
        else (lambda f: det(f) == "nrs1")
        if out["instrument"] == "NIRSPEC"
        else (lambda f: True)
    )
    for kind in ("uncal", "rateints", "calints"):
        a = [x for x in files if x[0] == kind and primary(x[1])]
        out[f"{kind}_n"] = len(a)
        out[f"{kind}_gb"] = f"{sum(x[2] for x in a) / GB:.3f}"
        b = [x for x in files if x[0] == kind and not primary(x[1])]
        out[f"{kind}_companion_n"] = len(b)
        out[f"{kind}_companion_gb"] = f"{sum(x[2] for x in b) / GB:.3f}"
    out["file_dataRights"] = ";".join(sorted({x[3] for x in files}))
    out["uncal_files"] = ";".join(sorted(x[1] for x in files if x[0] == "uncal" and primary(x[1])))
    segs = sum(int(r["exsegtot"]) for r in sci)
    if out["uncal_n"] != segs:
        flags.append(f"{out['uncal_n']} primary uncal files but exsegtot says {segs} segments")
    if out["rateints_n"] != out["uncal_n"] or out["calints_n"] != out["uncal_n"]:
        flags.append(
            f"file counts differ: uncal {out['uncal_n']}, rateints {out['rateints_n']}, calints {out['calints_n']}"
        )
    if out["file_dataRights"] != "PUBLIC":
        flags.append(f"file dataRights {out['file_dataRights']}")
    # transit test
    p = params[planet]
    per, dur = float(p["pl_orbper"]), float(p["pl_trandur"]) / 24
    t0 = float(p["pl_tranmid"])
    out["ephem_file"] = "records/planet_parameters/reduction_params.csv"
    out["period_d"], out["t0_archive_bjd"], out["t14_h"] = f"{per:.8f}", f"{t0:.5f}", f"{dur * 24:.4f}"
    tt_archive = transit_test(start_bjd, end_bjd, t0, per, dur)
    t0_used = MEASURED_T0_BJD.get(planet, t0)
    tt = transit_test(start_bjd, end_bjd, t0_used, per, dur)
    out["t0_used_bjd"] = f"{t0_used:.5f}"
    out["t0_source"] = "measured (targets.toml t0_start_bjd, visit 3385/2)" if planet in MEASURED_T0_BJD else "Archive"
    out["epoch"] = tt["epoch"]
    out["tc_pred_bjd_tdb"] = f"{tt['tc']:.5f}"
    out["T1_bjd_tdb"], out["T4_bjd_tdb"] = f"{tt['t1']:.5f}", f"{tt['t4']:.5f}"
    out["tc_minus_exp_mid_h"] = f"{tt['tc_minus_mid_h']:+.2f}"
    out["baseline_before_T1_h"], out["baseline_after_T4_h"] = f"{tt['before_h']:+.2f}", f"{tt['after_h']:+.2f}"
    out["transit_fraction_covered"] = f"{tt['frac']:.3f}"
    out["transit_coverage"] = tt["kind"]
    out["coverage_min_if_tc_off_by_30min"] = f"{tt['frac_min_pm30min']:.3f}"
    out["eclipse_fraction_covered"] = f"{tt['eclipse_frac']:.3f}"
    out["archive_only_coverage"] = (
        f"{tt_archive['kind']} ({tt_archive['frac']:.3f}, tc-mid {tt_archive['tc_minus_mid_h']:+.2f} h)"
    )
    if tt["kind"] != "full":
        flags.append(f"transit coverage {tt['kind']} (fraction {tt['frac']:.3f})")
    elif min(tt["before_h"], tt["after_h"]) < 0.5:
        flags.append(f"full transit but baseline only {min(tt['before_h'], tt['after_h']):.2f} h on one side")
    if tt["eclipse_frac"] > 0:
        flags.append(f"exposure also overlaps the predicted eclipse ({tt['eclipse_frac']:.3f})")
    if planet in MEASURED_T0_BJD:
        flags.append(f"uses measured t0; Archive ephemeris alone gives {out['archive_only_coverage']}")
    out["flags"] = " | ".join(flags)
    print(
        "  ",
        {
            k: out[k]
            for k in (
                "nints",
                "ngroups",
                "readpatt",
                "subarray",
                "public_today",
                "transit_coverage",
                "transit_fraction_covered",
                "uncal_n",
                "uncal_gb",
                "flags",
            )
        },
        flush=True,
    )
    return out


def main():
    """Run every visit in VISITS and write visits.csv beside this file."""
    if not PARAMS.is_file():
        raise SystemExit(f"planet parameters file not found: {PARAMS}")
    print("today", TODAY, "system", Time.now().iso, flush=True)
    params = {r["pl_name"]: r for r in csv.DictReader(open(PARAMS))}
    results = []
    for v in VISITS:
        results.append(run_visit(*v, params))
    keys = list(dict.fromkeys(k for r in results for k in r))
    with open(HERE / "visits.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(results)
    print("\nDONE", len(results), "visits", flush=True)


if __name__ == "__main__":
    main()
