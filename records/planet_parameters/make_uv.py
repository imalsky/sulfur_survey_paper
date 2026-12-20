"""Assign each host star the MUSCLES spectrum with the nearest effective temperature.

Reads `downloads/muscles/urls.txt` and `pscomppars.csv` in the hosts_params folder of the vulcan-retrieval scratch
(set by `D`). Writes `muscles_stars.csv` (the MUSCLES stars with their Teff and source) and `uv_assignment.csv`
(each host's chosen star, the runner-up and the margin in K) there. A host that is itself in the MUSCLES list
keeps its own spectrum.
"""

import csv, os

D = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/hosts_params"
B = "https://archive.stsci.edu/hlsps/muscles"
LOYD = "Loyd et al. 2016 (arXiv:1604.04776) Table 2, MUSCLES (PHOENIX-fit) Teff"
BEHR = "Behr et al. 2023 (arXiv:2306.05322) Table 1"
WIL = "Wilson et al. 2025 (arXiv:2411.07394) Table 2 (from Pineda et al. 2021)"
# name, slug, version dir, Teff, literature Teff (Loyd only), source
S = [
    ("GJ 1214", "gj1214", "v22", 2935, 2817, LOYD),
    ("GJ 876", "gj876", "v22", 3062, 3129, LOYD),
    ("GJ 436", "gj436", "v22", 3281, 3416, LOYD),
    ("GJ 581", "gj581", "v22", 3295, 3442, LOYD),
    ("GJ 667C", "gj667c", "v22", 3327, 3445, LOYD),
    ("GJ 176", "gj176", "v22", 3416, 3679, LOYD),
    ("GJ 832", "gj832", "v22", 3816, 3416, LOYD),
    ("HD 85512", "hd85512", "v22", 4305, 4400, LOYD),
    ("HD 40307", "hd40307", "v22", 4783, 4783, LOYD),
    ("HD 97658", "hd97658", "v22", 5156, 5170, LOYD),
    ("eps Eri", "v-eps-eri", "v22", 5162, 5049, LOYD),
    (
        "GJ 551 (Prox Cen)",
        "gj551",
        "v22",
        2800,
        3054,
        "Prox Cen reduction notes (v22): PHOENIX Teff used in SED = 2800 K; literature 3054 K (Boyajian+2012)",
    ),
    ("WASP-17", "wasp-17", "v23-v24", 6548, None, BEHR),
    ("HD 149026", "hd-149026", "v23-v24", 6084, None, BEHR),
    ("WASP-127", "wasp-127", "v23-v24", 5828, None, BEHR),
    ("WASP-77A", "wasp-77a", "v23-v24", 5605, None, BEHR),
    ("TOI-193", "toi-193", "v23-v24", 5443, None, BEHR),
    ("HAT-P-26", "hat-p-26", "v23-v24", 5062, None, BEHR),
    ("HAT-P-12", "hat-p-12", "v23-v24", 4653, None, BEHR),
    ("WASP-43", "wasp-43", "v23-v24", 4124, None, BEHR),
    ("L 678-39", "l-678-39", "v23-v24", 3490, None, BEHR),
    ("L 98-59", "l-98-59", "v23-v24", 3429, None, BEHR),
    ("LP 791-18", "lp-791-18", "v23-v24", 2949, None, BEHR),
    ("TRAPPIST-1", "trappist-1", "v25", 2619, None, WIL),
    ("LHS 2686", "lhs-2686", "v25", 3119, None, WIL),
    ("GJ 699", "gj699", "v25", 3223, None, WIL),
    ("GJ 729", "gj729", "v25", 3248, None, WIL),
    ("GJ 1132", "gj1132", "v25", 3196, None, WIL),
    ("L 980-5", "l-980-5", "v25", 3278, None, WIL),
    ("GJ 674", "gj674", "v25", 3404, None, WIL),
    ("GJ 15A", "gj15a", "v25", 3601, None, WIL),
    ("GJ 163", "gj163", "v25", 3460, None, WIL),
    ("GJ 849", "gj849", "v25", 3492, None, WIL),
    ("GJ 649", "gj649", "v25", 3621, None, WIL),
    ("GJ 676A", "gj676a", "v25", 4014, None, WIL),
]
urls = {l.strip().split("/")[-2]: l.strip() for l in open(D + "/downloads/muscles/urls.txt")}
with open(D + "/muscles_stars.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        ["star", "release_dir", "teff_K", "teff_literature_K", "teff_source", "adapt_const_res_sed_exists", "url"]
    )
    for n, s, v, t, tl, src in S:
        w.writerow([n, v, t, tl if tl else "", src, "yes" if s in urls else "NO", urls[s]])
OWN = {"HAT-P-12": "HAT-P-12", "HAT-P-26": "HAT-P-26", "WASP-17": "WASP-17", "WASP-127": "WASP-127"}
rows = list(csv.DictReader(open(D + "/pscomppars.csv")))
out = csv.writer(open(D + "/uv_assignment.csv", "w"))
out.writerow(
    [
        "host",
        "host_teff_K",
        "muscles_star",
        "muscles_teff_K",
        "own_or_nearest",
        "delta_K",
        "runner_up",
        "runner_up_delta_K",
        "margin_K",
        "file_path",
        "url",
    ]
)


def nearest(T, key):
    """Return the MUSCLES stars sorted by the distance of their key value from the temperature T."""
    r = sorted(S, key=lambda x: abs(key(x) - T))
    return r


for r in rows:
    pl = r["pl_name"]
    host = r["hostname"]
    T = float(r["st_teff"])
    own = next((x for x in S if x[0] == host), None)
    srt = nearest(T, lambda x: x[3])
    if own:
        a = own
        kind = "own"
    else:
        a = srt[0]
        kind = "nearest"
    ru = srt[1] if srt[0] is a else srt[0]
    # for 'own', margin not relevant
    m = abs(ru[3] - T) - abs(a[3] - T) if kind == "nearest" else ""
    path = (
        "records/planet_parameters/downloads/muscles/" + urls[a[1]].split("/")[-1]
    )  # beside this table, from the paper folder
    out.writerow(
        [
            host,
            T,
            a[0],
            a[3],
            kind,
            a[3] - T,
            ru[0] if kind == "nearest" else "",
            ru[3] - T if kind == "nearest" else "",
            m,
            path,
            urls[a[1]],
        ]
    )
    lit = nearest(T, lambda x: x[4] if x[4] else x[3])[0]
    flag = ""
    if kind == "nearest":
        if m < 100:
            flag += " MARGIN<100K"
        if lit[0] != a[0]:
            flag += f" [lit-Teff nearest: {lit[0]}]"
    print(
        f"{host:10s} {T:6.0f} -> {a[0]:18s} {a[3]:5d} {kind:8s} d={a[3] - T:+6.0f}  "
        f"runner-up {ru[0] if kind == 'nearest' else '':14s} "
        f"{ru[3] - T if kind == 'nearest' else 0:+6.0f} margin={m if m != '' else ''}{flag}"
    )
