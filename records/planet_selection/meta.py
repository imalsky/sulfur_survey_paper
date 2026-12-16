"""Per-file instrument keywords (ngroups, nints, subarray, date) from the MAST JWST keyword service.
Writes meta_all.csv for every *ints, rate or cal file (the keyword service holds no uncal rows; the keywords are the same) of the chosen program/observation pairs.
"""

import csv, json, requests

URL = "https://mast.stsci.edu/api/v0/invoke"
PAIRS = {  # service -> [(program, obs)]
    "Nirspec": [
        (1366, 3),
        (5634, 1),
        (1312, 3),
        (1312, 104),
        (2437, 1),
        (4082, 1),
        (3385, 1),
        (3385, 2),
        (5924, 8),
        (2062, 3),
        (1281, 2),
        (3969, 1),
        (3969, 5),
        (3838, 1),
        (3838, 2),
        (3838, 3),
        (3838, 4),
        (3838, 5),
        (1353, 3),
        (1353, 4),
        (3154, 1),
    ],
    "Nircam": [(1185, 8), (1185, 9), (1185, 1), (1633, 4), (1633, 5), (1274, 1), (1274, 2), (1274, 3)],
}
KEEP = [
    "filename",
    "program",
    "observtn",
    "visit",
    "targname",
    "instrume",
    "detector",
    "filter",
    "grating",
    "subarray",
    "readpatt",
    "ngroups",
    "nints",
    "nresets",
    "exsegnum",
    "exsegtot",
    "intstart",
    "intend",
    "date_obs_mjd",
    "exp_type",
    "tsovisit",
    "effinttm",
    "pupil",
]
out = []
for svc, pairs in PAIRS.items():
    for prog, obs in pairs:
        req = {
            "service": "Mast.Jwst.Filtered." + svc,
            "format": "json",
            "params": {
                "columns": "*",
                "pagesize": 2000,
                "page": 1,
                "filters": [
                    {"paramName": "program", "values": [str(prog)]},
                    {"paramName": "observtn", "values": [str(obs)]},
                ],
            },
        }
        d = requests.post(URL, data={"request": json.dumps(req)}, timeout=60).json()
        n = 0
        for r in d.get("data", []):
            if "ints.fits" in r["filename"] or r["filename"].endswith(("_rate.fits", "_cal.fits")):
                out.append({k: r.get(k) for k in KEEP})
                n += 1
        print(svc, prog, obs, d.get("status"), len(d.get("data", [])), "rows", n, "rateints", flush=True)
with open("meta_all.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=KEEP)
    w.writeheader()
    w.writerows(out)
