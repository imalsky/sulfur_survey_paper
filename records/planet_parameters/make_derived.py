"""Write derived.csv: the equilibrium temperature of each planet and the relative error of its mass.

Reads `pscomppars.csv`. Teq assumes zero albedo and full heat redistribution, Teq = Teff * sqrt(1 / (2 a/R*)), and is
compared with the Archive value.
"""

import csv, math

rows = list(csv.DictReader(open("pscomppars.csv")))
out = csv.writer(open("derived.csv", "w"))
out.writerow(
    [
        "pl_name",
        "st_teff_K",
        "pl_ratdor",
        "Teq_K_zeroalbedo_fullredist",
        "pl_eqt_archive_K",
        "Teq_minus_archive_K",
        "pl_bmassj",
        "mass_err1",
        "mass_err2",
        "mass_relerr_mean",
        "mass_relerr_max",
        "pl_bmassprov",
    ]
)
for r in rows:
    T = float(r["st_teff"])
    a = float(r["pl_ratdor"])
    teq = T * math.sqrt(1 / (2 * a))
    m = float(r["pl_bmassj"])
    e1 = float(r["pl_bmassjerr1"])
    e2 = abs(float(r["pl_bmassjerr2"]))
    eq = r["pl_eqt"]
    out.writerow(
        [
            r["pl_name"],
            T,
            a,
            round(teq, 1),
            eq,
            round(teq - float(eq), 1) if eq else "",
            m,
            e1,
            e2,
            round((e1 + e2) / 2 / m, 4),
            round(max(e1, e2) / m, 4),
            r["pl_bmassprov"],
        ]
    )
    print(
        f"{r['pl_name']:12s} T={T:6.0f} a/R={a:6.2f} Teq={teq:6.0f} arch={eq:>7s} m={m:.4f} "
        f"rel={(e1 + e2) / 2 / m * 100:5.1f}% max={max(e1, e2) / m * 100:5.1f}%"
    )
