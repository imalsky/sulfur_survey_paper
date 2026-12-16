"""Combine obs_all.csv, products_all/extra.csv and meta_all.csv into inventory.csv and docs/records/jwst_inventory.md."""

import csv, re, collections
from astropy.time import Time

TODAY = Time("2026-12-10").mjd
GB = 1e9  # decimal gigabytes (bytes / 1e9)
obs = list(csv.DictReader(open("obs_all.csv")))
prods = list(csv.DictReader(open("products_all.csv"))) + list(csv.DictReader(open("products_extra.csv")))
meta = list(csv.DictReader(open("meta_all.csv")))


def key_of(obs_id):
    """Return (program, observation) as integers from a JWST obs_id, or None if it does not match."""
    m = re.match(r"jw(\d{5})-?o?(\d{3})", obs_id)
    return (int(m.group(1)), int(m.group(2))) if m else None


rel = collections.defaultdict(list)
for r in obs:
    k = key_of(r["obs_id"])
    if k and r["t_obs_release"] not in ("nan", ""):
        rel[k].append(float(r["t_obs_release"]))


def is_science(fn):  # exposure token 04xxx; 02101/02102 are target-acquisition images
    """Return True if the file name is a science exposure, not a target-acquisition image."""
    return re.search(r"_04\d{3}_", fn) is not None


def is_sw(fn):  # NIRCam short-wavelength detector (nrca1-4, nrcb1-4); long = grism
    """Return True if the file name is from a NIRCam short-wavelength detector."""
    return re.search(r"_nrc[ab][1-4]_", fn) is not None


GROUP = {
    "WASP-39b": 1,
    "HAT-P-26b": 1,
    "WASP-127b": 1,
    "WASP-96b": 1,
    "TOI-1130b": 1,
    "HAT-P-1b": 1,
    "WASP-166b": 2,
    "HAT-P-12b": 2,
    "Kepler-12b": 3,
    "WASP-107b": 4,
    "HD 189733b": 4,
    "HD 209458b": 4,
}
groups = collections.OrderedDict()
ta_count = collections.Counter()
for p in prods:
    if not is_science(p["file"]):
        ta_count[(p["target"], int(p["program"]), int(p["obs"]), p["file"].rsplit("_", 1)[-1], is_sw(p["file"]))] += 1
        continue
    sw = p["mode"].startswith("NIRCam") and is_sw(p["file"])
    k = (
        p["target"],
        p["mode"] + (" SW photometry" if sw else (" grism LW" if p["mode"].startswith("NIRCam") else "")),
        int(p["program"]),
        int(p["obs"]),
    )
    groups.setdefault(k, []).append(p)
rows = []
for (tgt, mode, prog, obsn), ps in groups.items():
    sw = "SW photometry" in mode

    def sel(suf):
        """Return the files of this group whose name ends with the suffix."""
        return [p for p in ps if p["file"].endswith(suf)]

    u, ri, ci = sel("_uncal.fits"), sel("_rateints.fits"), sel("_calints.fits")
    ndet = len({re.search(r"_(nr\w+?)_uncal", p["file"]).group(1) for p in u})
    segs = sorted(
        {re.search(r"_(\d{5})_(\d{5})-seg(\d+)", p["file"]).groups() for p in u}
    )  # (exposure, exposure number, segment)
    ms = [
        m
        for m in meta
        if int(m["program"]) == prog
        and int(m["observtn"]) == obsn
        and is_science(m["filename"])
        and (m["instrume"] != "NIRCAM" or is_sw(m["filename"]) == sw)
    ]

    def uniq(f):
        """Return the distinct non-empty values of keyword f over the group, joined by slashes."""
        return "/".join(sorted({m[f] for m in ms if m[f]}, key=lambda x: (len(x), x)))

    dates = [float(m["date_obs_mjd"]) for m in ms if m["date_obs_mjd"]]
    date = Time(min(dates), format="mjd").isot[:16] if dates else ""
    r = max(rel[(prog, obsn)]) if rel[(prog, obsn)] else float("nan")
    rights = {p["rights"] for p in ps}
    public = "yes" if (rights == {"PUBLIC"} and r <= TODAY) else "NO"
    notes = (
        "%d science segment-exposures per detector x %d detectors (from filenames); exsegtot=%s; "
        "TA files excluded (%s); subarray=%s; ngroups=%s; "
        "nints=%s (total over exposure, per-segment in intstart/intend); readpatt=%s; filter=%s; grating=%s; "
        "release MJD %.1f (%s); calints files %d (%.2f GB); rateints files (science): %d; MAST target name tag: %s"
        % (
            len(segs),
            ndet,
            uniq("exsegtot"),
            "; ".join("%d %s" % (v, k[3]) for k, v in ta_count.items() if k[:3] == (tgt, prog, obsn) and k[4] == sw)
            or "none",
            uniq("subarray"),
            uniq("ngroups"),
            uniq("nints"),
            uniq("readpatt"),
            uniq("filter"),
            uniq("grating"),
            r,
            Time(r, format="mjd").isot[:10] if r == r else "?",
            len(ci),
            sum(int(p["size"]) for p in ci) / GB,
            len(ri),
            tgt,
        )
    )
    rows.append(
        dict(
            target=tgt,
            mode=mode,
            program=prog,
            obs=obsn,
            date=date,
            n_files_uncal=len(u),
            bytes_uncal=sum(int(p["size"]) for p in u),
            n_files_rateints=len(ri),
            bytes_rateints=sum(int(p["size"]) for p in ri),
            public=public,
            notes=notes,
            _ncal=len(ci),
            _bcal=sum(int(p["size"]) for p in ci),
            _nseg=len(segs),
            _sub=uniq("subarray"),
            _ng=uniq("ngroups"),
            _ni=uniq("nints"),
        )
    )
FIELDS = [
    "target",
    "mode",
    "program",
    "obs",
    "date",
    "n_files_uncal",
    "bytes_uncal",
    "n_files_rateints",
    "bytes_rateints",
    "public",
    "notes",
]
with open("inventory.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)


def tot(rs, f):
    """Return the sum of column f over the rows, in decimal GB."""
    return sum(r[f] for r in rs) / GB


g = lambda r: GROUP.get(r["target"], 5)
main = [r for r in rows if g(r) <= 4]
lw = [r for r in main if "SW phot" not in r["mode"]]
sw = [r for r in main if "SW photometry" in r["mode"]]
L = [
    "# MAST inventory (metadata only, queried 2026-12-10)\n",
    "Sizes are decimal GB from the MAST product list. "
    "Public = every product has dataRights PUBLIC and release date on or before 2026-12-10. "
    "ngroups/nints/subarray come from the MAST JWST keyword service "
    "(rateints/x1dints/calints rows of the same exposure; the service has no uncal rows) "
    "and are labelled inferred for uncal.\n",
    "| target | mode | prog | obs | date (UTC) | seg | subarray | ngroups | nints | uncal files | uncal GB "
    "| rateints files | rateints GB | public |",
    "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
]
for r in rows:
    L.append(
        "| %s | %s | %d | %d | %s | %d | %s | %s | %s | %d | %.2f | %d | %.2f | %s |"
        % (
            r["target"],
            r["mode"],
            r["program"],
            r["obs"],
            r["date"],
            r["_nseg"],
            r["_sub"],
            r["_ng"],
            r["_ni"],
            r["n_files_uncal"],
            r["bytes_uncal"] / GB,
            r["n_files_rateints"],
            r["bytes_rateints"] / GB,
            r["public"],
        )
    )
L += ["", "## Totals (decimal GB)", "", "| group | uncal GB | rateints GB |", "|---|---|---|"]
names = {1: "1 NIRSpec G395H", 2: "2 NIRSpec G395M", 3: "3 NIRSpec PRISM", 4: "4 NIRCam grism (LW only)"}
for k in (1, 2, 3, 4):
    rs = [r for r in lw if g(r) == k]
    L.append("| %s | %.2f | %.2f |" % (names[k], tot(rs, "bytes_uncal"), tot(rs, "bytes_rateints")))
L.append("| **groups 1-4 total** | **%.2f** | **%.2f** |" % (tot(lw, "bytes_uncal"), tot(lw, "bytes_rateints")))
L.append(
    "| NIRCam SW photometry (extra, not in totals above) | %.2f | %.2f |"
    % (tot(sw, "bytes_uncal"), tot(sw, "bytes_rateints"))
)
bow = [r for r in rows if g(r) == 5]
L += [
    "",
    "## Known-answer candidates",
    "",
    "BOWIE-ALIGN is program 3838 in MAST (program 3171 is the red-dwarf PRISM program). "
    "WASP-17b and WASP-94Ab are not in 3838 in MAST; they appear under other programs, listed for reference.",
    "",
    "| target | prog | obs | uncal files | uncal GB | rateints GB | public |",
    "|---|---|---|---|---|---|---|",
]
for r in sorted(bow, key=lambda r: r["bytes_uncal"]):
    L.append(
        "| %s | %d | %d | %d | %.2f | %.2f | %s |"
        % (
            r["target"],
            r["program"],
            r["obs"],
            r["n_files_uncal"],
            r["bytes_uncal"] / GB,
            r["bytes_rateints"] / GB,
            r["public"],
        )
    )
b3838 = [r for r in bow if r["program"] == 3838]
sm = min(b3838, key=lambda r: r["bytes_uncal"])
L += ["", "Smallest in program 3838: **%s** (%.2f GB uncal)." % (sm["target"], sm["bytes_uncal"] / GB)]
sm2 = min(bow, key=lambda r: r["bytes_uncal"])
L += ["Smallest of all seven names asked: **%s** (%.2f GB uncal)." % (sm2["target"], sm2["bytes_uncal"] / GB)]
open("../../docs/records/jwst_inventory.md", "w").write("\n".join(L) + "\n")  # run from this folder
print("\n".join(L))
