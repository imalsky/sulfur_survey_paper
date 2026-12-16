"""Build candidates.csv and passing_not_in_survey.csv from cuts_1to4.csv, mast_matches.csv, ephem.csv."""

import csv, collections, datetime

NOW_MJD = (
    datetime.datetime.now(datetime.timezone.utc) - datetime.datetime(1858, 11, 17, tzinfo=datetime.timezone.utc)
).total_seconds() / 86400
SURVEY = [
    "WASP-39 b",
    "WASP-107 b",
    "HAT-P-12 b",
    "WASP-17 b",
    "HD 209458 b",
    "WASP-96 b",
    "WASP-166 b",
    "WASP-94 A b",
    "TOI-1130 b",
    "Kepler-12 b",
    "HD 189733 b",
    "HAT-P-26 b",
    "WASP-127 b",
    "HAT-P-1 b",
    "NGTS-2 b",
    "HAT-P-30 b",
    "WASP-15 b",
    "TrES-4 b",
    "WASP-80 b",
]
FULL = {
    "F290LP;G395H": "NIRSpec G395H",
    "F290LP;G395M": "NIRSpec G395M",
    "CLEAR;PRISM": "NIRSpec PRISM",
    "F444W;GRISMR": "NIRCam F444W grism",
}
PARTIAL = {"F322W2;GRISMR": "NIRCam F322W2 grism", "F356W;GRISMR": "NIRCam F356W grism"}


def f(x):
    """Return x as a float, or None if it is empty or not a number."""
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


eph = {r["pl_name"]: r for r in csv.DictReader(open("ephem.csv"))}
cands = list(csv.DictReader(open("cuts_1to4.csv")))
named_extra = [n for n in SURVEY + ["WASP-52 b"] if n not in {c["pl_name"] for c in cands}]
arch = {r["pl_name"]: r for r in csv.DictReader(open("pscomppars_transiting.csv"))}
matches = list(csv.DictReader(open("mast_matches.csv")))
by_planet = collections.defaultdict(list)
for m in matches:
    by_planet[m["pl_name"]].append(m)


def phase_class(planet, tmin, tmax):
    """Classify a visit (MJD start and end) as transit, eclipse, phase curve or unclear from the archive ephemeris."""
    e = eph.get(planet)
    tm = f(e["pl_tranmid"]) if e else None
    P = f(e["pl_orbper"]) if e else None
    if not tm or not P:
        return "unclear (no ephemeris)", None
    mid = (tmin + tmax) / 2 + 2400000.5
    ph = ((mid - tm) / P + 0.5) % 1 - 0.5  # in [-0.5, 0.5); 0 = mid-transit
    span = tmax - tmin
    if span > 0.6 * P:
        return "phase curve (span > 0.6 P, inferred)", ph
    if abs(ph) < 0.1:
        return "transit (inferred from ephemeris)", ph
    if abs(abs(ph) - 0.5) < 0.1:
        return "eclipse (inferred from ephemeris)", ph
    return "unclear (phase %.2f)" % ph, ph


def groups(planet):
    """Group the MAST matches of a planet into visits (program, observation, instrument, filters)."""
    g = collections.defaultdict(list)
    for m in by_planet[planet]:
        g[(m["proposal_id"], m["obs_number"], m["instrument"], m["filters"])].append(m)
    out = []
    for (prop, obsn, inst, filt), v in sorted(g.items()):
        ts = [x for x in v if x["dataproduct_type"] == "timeseries"]
        planned = [x for x in v if x["calib_level"] == "-1"]
        rec = dict(proposal_id=prop, obs_number=obsn, instrument=inst, filters=filt, title=v[0]["obs_title"])
        if ts:
            tmin = min(f(x["t_min"]) for x in ts)
            tmax = max(f(x["t_max"]) for x in ts)
            rel = max(f(x["t_obs_release"]) for x in ts)
            rec.update(
                status="public" if rel <= NOW_MJD and all(x["dataRights"] == "PUBLIC" for x in ts) else "proprietary",
                release_mjd=rel,
                date_start_mjd=tmin,
                date_end_mjd=tmax,
            )
            rec["kind"], rec["phase"] = phase_class(planet, tmin, tmax)
        elif planned:
            rec.update(status="planned/not observed (calib_level -1, no dates)", kind="n/a")
        else:
            continue
        out.append(rec)
    return out


def mjd2date(x):
    """Convert a Modified Julian Date to a YYYY-MM-DD string."""
    return (datetime.datetime(1858, 11, 17) + datetime.timedelta(days=x)).strftime("%Y-%m-%d")


rows = []
for c in cands + [
    dict(
        pl_name=n,
        hostname=arch[n]["hostname"],
        mass_class="named_not_in_cuts_1to4",
        pl_bmassj=arch[n]["pl_bmassj"],
        mass_prov=arch[n]["pl_bmassprov"],
        pl_msinij=arch[n]["pl_msinij"],
        teq_K="",
        st_teff=arch[n]["st_teff"],
        ratdor_source="",
        ratdor_used="",
    )
    for n in named_extra
]:
    n = c["pl_name"]
    gs = groups(n)

    def desc(g):
        """Return a short label of one visit group: program, observation, status, event, phase and date."""
        return (
            f"{g['proposal_id']}-o{g['obs_number']}:{g['status'].split(' ')[0]}:{g.get('kind', '').split(' ')[0]}"
            + (f"(ph={g['phase']:+.2f},{mjd2date(g['date_start_mjd'])})" if g.get("phase") is not None else "")
        )

    full = [g for g in gs if g["filters"] in FULL]
    part = [g for g in gs if g["filters"] in PARTIAL]
    pub_full = [g for g in full if g["status"] == "public"]
    pub_full_tr = [g for g in pub_full if g["kind"].startswith("transit")]
    pub_full_un = [g for g in pub_full if g["kind"].startswith("unclear")]
    row = dict(c)
    row.update(
        in_survey="yes" if n in SURVEY else "no",
        jwst_full_modes_any="; ".join(
            sorted(
                {FULL[g["filters"]] for g in full if g["status"] != "planned/not observed (calib_level -1, no dates)"}
            )
        ),
        jwst_full_obs="; ".join(f"{FULL[g['filters']]} {desc(g)}" for g in full),
        jwst_partial_obs="; ".join(f"{PARTIAL[g['filters']]} {desc(g)}" for g in part),
        public_full_modes="; ".join(sorted({FULL[g["filters"]] for g in pub_full})),
        public_full_transit_or_unclear_modes="; ".join(sorted({FULL[g["filters"]] for g in pub_full_tr})),
        programs="; ".join(sorted({g["proposal_id"] for g in gs})),
        pass_cut5=("yes" if pub_full_tr else "unclear" if pub_full_un else "no"),
        cut5_note=(
            "public full coverage, transit/eclipse not confirmed "
            "(phase does not match this planet's transit or eclipse)"
            if pub_full_un and not pub_full_tr
            else "public full coverage but eclipse/phase only"
            if pub_full and not pub_full_tr
            else "full coverage observed but proprietary only"
            if full
            and all(g["status"].startswith("proprietary") or g["status"].startswith("planned") for g in full)
            and any(g["status"] == "proprietary" for g in full)
            else "full coverage planned only (not observed)"
            if full and all(g["status"].startswith("planned") for g in full)
            else "partial (F322W2/F356W) only"
            if part and not full
            else ""
        ),
        pass_cut5_mass_ok="",
    )
    row["titles"] = " | ".join(sorted({g["title"][:60] for g in gs}))
    row["_groups"] = gs
    rows.append(row)

fields = [
    "pl_name",
    "hostname",
    "mass_class",
    "pl_bmassj",
    "mass_prov",
    "pl_msinij",
    "teq_K",
    "st_teff",
    "ratdor_source",
    "in_survey",
    "pass_cut5",
    "cut5_note",
    "public_full_transit_or_unclear_modes",
    "public_full_modes",
    "jwst_full_obs",
    "jwst_partial_obs",
    "programs",
    "titles",
    "pl_radj",
    "ra",
    "dec",
]


def write(fn, rs):
    """Write the rows to a CSV file with the columns in `fields`."""
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rs)


write("candidates.csv", rows)
passing = [
    r
    for r in rows
    if r["pass_cut5"] in ("yes", "unclear") and r["in_survey"] == "no" and r["mass_class"] != "named_not_in_cuts_1to4"
]
write("passing_not_in_survey.csv", passing)
import pickle

pickle.dump(rows, open("rows.pkl", "wb"))
print(
    "cuts1-4 total",
    len(cands),
    "; pass cut5:",
    collections.Counter(r["pass_cut5"] for r in rows if r["mass_class"] != "named_not_in_cuts_1to4"),
    "; not in survey:",
    len(passing),
)
for r in rows:
    if r["in_survey"] == "yes" or r["pl_name"] == "WASP-52 b" or r in passing:
        print(
            r["pl_name"],
            r["mass_class"],
            r["pl_bmassj"],
            r["teq_K"],
            r["st_teff"],
            "| in_survey",
            r["in_survey"],
            "| p5",
            r["pass_cut5"],
            "|",
            r["cut5_note"],
            "|",
            r["jwst_full_obs"],
            "|| partial:",
            r["jwst_partial_obs"],
        )
