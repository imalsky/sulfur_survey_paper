"""Combine obs_all.csv, products_all/extra.csv and meta_all.csv into inventory.csv."""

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
