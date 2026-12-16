"""List JWST observation records (metadata only) for each target; save to obs_all.csv."""

from astroquery.mast import Observations
from astropy.table import vstack

Observations.TIMEOUT = 60
names = {
    "WASP-39": ["WASP-39*", "WASP-039*"],
    "HAT-P-26": ["HAT-P-26*", "HATP26*", "HAT-P-26"],
    "WASP-127": ["WASP-127*"],
    "WASP-96": ["WASP-96*"],
    "TOI-1130": ["TOI-1130*"],
    "HAT-P-1": ["HAT-P-1", "HAT-P-1*"],
    "WASP-166": ["WASP-166*"],
    "HAT-P-12": ["HAT-P-12*"],
    "Kepler-12": ["KEPLER-12*", "Kepler-12*"],
    "WASP-107": ["WASP-107*"],
    "HD 189733": ["HD-189733*", "HD 189733*", "HD189733*"],
    "HD 209458": ["HD-209458*", "HD 209458*", "HD209458*"],
    "HAT-P-30": ["HAT-P-30*"],
    "KELT-7": ["KELT-7*"],
    "NGTS-2": ["NGTS-2*"],
    "TrES-4": ["TRES-4*", "TrES-4*"],
    "WASP-15": ["WASP-15*"],
    "WASP-17": ["WASP-17*"],
    "WASP-94A": ["WASP-94*"],
}
rows = []
for tgt, pats in names.items():
    seen = set()
    for p in pats:
        try:
            t = Observations.query_criteria(obs_collection="JWST", target_name=p)
        except Exception as e:
            print(tgt, p, "ERR", e)
            continue
        for r in t:
            if r["obsid"] in seen:
                continue
            seen.add(r["obsid"])
            rows.append((tgt, r))
    print(tgt, len(seen), flush=True)
import csv

cols = [
    "target",
    "obsid",
    "target_name",
    "instrument_name",
    "filters",
    "obs_id",
    "proposal_id",
    "dataproduct_type",
    "calib_level",
    "t_min",
    "t_exptime",
    "t_obs_release",
    "dataRights",
    "obs_title",
    "proposal_pi",
]
with open("obs_all.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    for tgt, r in rows:
        w.writerow([tgt] + [r[c] for c in cols[1:]])
