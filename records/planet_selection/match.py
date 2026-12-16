"""Cross-match MAST JWST rows with cuts_1to4.csv + named planets by position; write mast_matches.csv."""

import csv, glob, math, re, datetime

NOW_MJD = (
    datetime.datetime.now(datetime.timezone.utc) - datetime.datetime(1858, 11, 17, tzinfo=datetime.timezone.utc)
).total_seconds() / 86400
RAD_DEG = 0.01
cands = list(csv.DictReader(open("cuts_1to4.csv")))
named = [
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
    "WASP-52 b",
]
arch = {r["pl_name"]: r for r in csv.DictReader(open("pscomppars_transiting.csv"))}
targets = {c["pl_name"]: (float(c["ra"]), float(c["dec"])) for c in cands}
for n in named:
    if n in arch and n not in targets:
        targets[n] = (float(arch[n]["ra"]), float(arch[n]["dec"]))
    if n not in arch:
        print("NOT IN ARCHIVE (tran_flag=1):", n)
mast = []
for fn in glob.glob("mast_NIRSPEC_*.csv") + glob.glob("mast_NIRCAM_*.csv"):
    mast += list(csv.DictReader(open(fn)))
# dedupe on obs_id + obsid
seen = set()
rows = []
for r in mast:
    k = r["obsid"]
    if k in seen:
        continue
    seen.add(k)
    rows.append(r)
print("MAST rows", len(rows))


def obsnum(obs_id):
    """Return the observation number (three digits) from a JWST obs_id, or "?" if it does not match."""
    m = re.match(r"jw(\d{5})(\d{3})(\d{3})", obs_id)
    if m:
        return m.group(2)
    m = re.match(r"jw(\d{5})-o(\d{3})", obs_id)
    return m.group(2) if m else "?"


out = []
for r in rows:
    try:
        ra = float(r["s_ra"])
        dec = float(r["s_dec"])
    except ValueError:
        continue
    for name, (tra, tdec) in targets.items():
        if abs(dec - tdec) > RAD_DEG:
            continue
        dra = (ra - tra) * math.cos(math.radians(tdec))
        if abs(dra) > RAD_DEG:
            continue
        sep = math.hypot(dra, dec - tdec)
        if sep <= RAD_DEG:
            out.append(
                dict(
                    pl_name=name,
                    sep_arcsec=f"{sep * 3600:.1f}",
                    instrument=r["instrument_name"],
                    filters=r["filters"],
                    dataproduct_type=r["dataproduct_type"],
                    calib_level=r["calib_level"],
                    proposal_id=r["proposal_id"],
                    obs_number=obsnum(r["obs_id"]),
                    obs_id=r["obs_id"],
                    target_name=r["target_name"],
                    obs_title=r["obs_title"],
                    t_min=r["t_min"],
                    t_max=r["t_max"],
                    t_obs_release=r["t_obs_release"],
                    dataRights=r["dataRights"],
                    intentType=r["intentType"],
                    obsid=r["obsid"],
                )
            )
w = csv.DictWriter(open("mast_matches.csv", "w", newline=""), fieldnames=list(out[0]))
w.writeheader()
w.writerows(out)
print("matches", len(out), "planets", len({o["pl_name"] for o in out}), "NOW_MJD", NOW_MJD)
