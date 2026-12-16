"""Build wasp80b_inventory.csv (and WASP-52b inventory print) from cone_*_obs.csv and cone_*_products.csv."""

import csv, re, collections, datetime, sys

eph = {r["pl_name"]: r for r in csv.DictReader(open("ephem.csv"))}
NOW_MJD = (
    datetime.datetime.now(datetime.timezone.utc) - datetime.datetime(1858, 11, 17, tzinfo=datetime.timezone.utc)
).total_seconds() / 86400


def d(x):
    """Convert a Modified Julian Date to a YYYY-MM-DD string."""
    return (datetime.datetime(1858, 11, 17) + datetime.timedelta(days=float(x))).strftime("%Y-%m-%d")


def key_from(s):
    """Return (program, observation) from a JWST observation or file name, or None if it does not match."""
    m = re.match(r"jw(\d{5})(\d{3})(\d{3})", s)
    if m:
        return (str(int(m.group(1))), m.group(2))
    m = re.match(r"jw(\d{5})-o(\d{3})", s)
    return (str(int(m.group(1))), m.group(2)) if m else None


def inventory(name, outfn):
    """Write the visit inventory of one planet from its cone-search tables and print the rows."""
    obs = list(csv.DictReader(open(f"cone_{name}_obs.csv")))
    prods = list(csv.DictReader(open(f"cone_{name}_products.csv")))
    g = collections.defaultdict(list)
    for o in obs:
        k = key_from(o["obs_id"])
        g[(k, o["instrument_name"], o["filters"])].append(o)
    uncal = collections.defaultdict(dict)
    rights = collections.defaultdict(set)
    for p in prods:
        k = key_from(p["filename"])
        if k is None:
            continue
        rights[k].add(p["dataRights"])
        if p["subgroup"] == "UNCAL":
            uncal[k][p["filename"]] = int(float(p["size_bytes"]))
    rows = []
    for (k, inst, filt), v in sorted(g.items()):
        ts = [x for x in v if x["t_min"] not in ("", "nan")]
        tmin = min(float(x["t_min"]) for x in ts)
        tmax = max(float(x["t_max"]) for x in ts)
        rel = max(float(x["t_obs_release"]) for x in v)
        files = uncal.get(k, {})
        if inst == "NIRCAM/GRISM":
            files = {n: z for n, z in files.items() if "long" in n}
        elif inst == "NIRCAM/IMAGE":
            files = {n: z for n, z in files.items() if "long" not in n}
        pl = name + " b"
        e = eph[pl]
        P = float(e["pl_orbper"])
        tm = float(e["pl_tranmid"])
        ph = (((tmin + tmax) / 2 + 2400000.5 - tm) / P + 0.5) % 1 - 0.5
        kind = "transit" if abs(ph) < 0.1 else "eclipse" if abs(abs(ph) - 0.5) < 0.1 else "unclear"
        rows.append(
            dict(
                planet=name,
                program=k[0],
                observation=k[1],
                instrument=inst,
                filters=filt,
                dataproduct_types="/".join(sorted({x["dataproduct_type"] for x in v})),
                program_title=v[0]["obs_title"],
                inferred_event=f"{kind} (phase {ph:+.2f}, from archive ephemeris)",
                obs_start_utc=d(tmin),
                obs_end_utc=d(tmax),
                duration_h=f"{(tmax - tmin) * 24:.1f}",
                release_date=d(rel),
                status="public" if rel <= NOW_MJD and rights[k] <= {"PUBLIC"} else "proprietary",
                n_uncal_files=len(files),
                uncal_total_GB=f"{sum(files.values()) / 1e9:.2f}",
            )
        )
    with open(outfn, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


inventory("WASP-80", "wasp80b_inventory.csv")
print("----")
inventory("WASP-52", "wasp52b_inventory.csv")
