"""Pick each planet's most precise a/R* from the saved Archive PS rows (ars/ars_ps_rows.csv): the mass rule's twin."""

import csv
import html
import re

rows = list(csv.DictReader(open("ars/ars_ps_rows.csv")))
out = []
for n in sorted({r["pl_name"] for r in rows}):
    rs = [r for r in rows if r["pl_name"] == n and r["pl_ratdor"] and r["pl_ratdorerr1"] and r["pl_ratdorerr2"]]

    def frac(r):
        """Return the mean fractional error of a/R* of a PS row."""
        return 0.5 * (float(r["pl_ratdorerr1"]) - float(r["pl_ratdorerr2"])) / float(r["pl_ratdor"])

    rs.sort(key=lambda r: r["pl_pubdate"], reverse=True)
    b = sorted(rs, key=frac)[0]  # a stable sort: ties go to the newer publication
    ref = html.unescape(re.sub(r"<[^>]+>", "", b["pl_refname"])).strip()
    out.append(dict(pl_name=n, ratdor=b["pl_ratdor"], frac_err=f"{frac(b):.5f}", reference=ref, n_rows=len(rs)))
with open("ars/ars_most_precise.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
