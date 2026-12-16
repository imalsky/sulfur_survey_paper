"""Apply cuts 1-4 to pscomppars_transiting.csv; write cuts_1to4.csv (all incl. mass-missing/msini)."""

import csv, math

rows = list(csv.DictReader(open("pscomppars_transiting.csv")))


def f(x):
    """Return x as a float, or None if it is empty or not a number."""
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


out = []
for r in rows:
    teff = f(r["st_teff"])
    ratdor = f(r["pl_ratdor"])
    a = f(r["pl_orbsmax"])
    rs = f(r["st_rad"])
    src = "pl_ratdor"
    if ratdor is None:
        if a is not None and rs:
            ratdor = a * 215.032 / rs
            src = "orbsmax/st_rad"
        else:
            ratdor = None
            src = "none"
    if teff is None or ratdor is None:
        continue
    teq = teff / math.sqrt(2 * ratdor)
    if not (700 <= teq <= 2000 and teff >= 4000):
        continue
    m = f(r["pl_bmassj"])
    if m is None:
        cls = "mass_missing"
    elif 0.05 <= m <= 2.0:
        cls = "pass_mass"
    else:
        continue
    prov = r["pl_bmassprov"]
    if cls == "pass_mass" and prov and prov != "Mass":
        cls = "pass_mass_nonmeasured:" + prov  # Msini or M-R relationship
    out.append(
        dict(
            pl_name=r["pl_name"],
            hostname=r["hostname"],
            ra=r["ra"],
            dec=r["dec"],
            mass_class=cls,
            pl_bmassj=r["pl_bmassj"],
            mass_prov=prov,
            pl_msinij=r["pl_msinij"],
            teq_K=f"{teq:.1f}",
            st_teff=r["st_teff"],
            ratdor_used=f"{ratdor:.3f}",
            ratdor_source=src,
            pl_eqt_archive=r["pl_eqt"],
            pl_radj=r["pl_radj"],
        )
    )
out.sort(key=lambda d: d["pl_name"])
w = csv.DictWriter(open("cuts_1to4.csv", "w", newline=""), fieldnames=list(out[0]))
w.writeheader()
w.writerows(out)
from collections import Counter

print(len(out), Counter(d["mass_class"].split(":")[0] for d in out), Counter(d["mass_class"] for d in out))
print("orbsmax-derived:", [d["pl_name"] for d in out if d["ratdor_source"] != "pl_ratdor"])
