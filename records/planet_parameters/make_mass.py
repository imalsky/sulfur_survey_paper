"""Pick the most precise measured planet mass from the NASA Exoplanet Archive PS table.

Queries every PS row (limit flag column is pl_bmassjlim in PS) for the survey planets, keeps rows with a measured mass
(pl_bmassprov = 'Mass', pl_bmassjlim = 0, value and both errors present), and picks
the row with the smallest mean fractional error. Ties go to the newer publication.
Run with the system python3 from any directory. Standard library only.
"""

import csv
import html
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TIMEOUT_S = 60
PLANETS = [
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
    "NGTS-2 b",
    "HAT-P-30 b",
    "WASP-15 b",
    "TrES-4 b",
    "HAT-P-1 b",
    "WASP-80 b",
    "GJ 3470 b",
    "HAT-P-11 b",
    "LTT 9779 b",
]
COLUMNS = [
    "pl_name",
    "pl_refname",
    "disc_pubdate",
    "pl_pubdate",
    "default_flag",
    "pl_bmassj",
    "pl_bmassjerr1",
    "pl_bmassjerr2",
    "pl_bmassprov",
    "pl_bmassjlim",
]


def fetch_ps_rows() -> str:
    """Return the Archive PS rows of the survey planets as CSV text; stop if the request fails."""
    names = ",".join("'" + n + "'" for n in PLANETS)
    adql = f"select {','.join(COLUMNS)} from ps where pl_name in ({names}) order by pl_name"
    data = urllib.parse.urlencode({"query": adql, "format": "csv"}).encode()
    try:
        with urllib.request.urlopen(TAP_URL, data=data, timeout=TIMEOUT_S) as resp:
            text = resp.read().decode("utf-8")
    except urllib.error.URLError as err:
        sys.exit(f"TAP request failed ({err}); stopping, no workaround attempted.")
    if not text.startswith("pl_name,"):
        sys.exit(f"TAP reply is not CSV (possible bot check); first 200 chars: {text[:200]!r}")
    return text


def to_float(s: str) -> float | None:
    """Return s as a float, or None if it is blank."""
    return float(s) if s.strip() else None


def ref_text(refname: str) -> str:
    """Return the reference text of an Archive refname field with its HTML tags removed."""
    return html.unescape(re.sub(r"<[^>]+>", "", refname)).strip()


def pub_date(row: dict) -> str:
    """Return the publication date of a PS row, falling back to the discovery date."""
    return row["pl_pubdate"] or row["disc_pubdate"]


def frac_err(row: dict) -> float:
    """Return the mean fractional error of the mass of a PS row."""
    m, e1, e2 = (float(row[k]) for k in ("pl_bmassj", "pl_bmassjerr1", "pl_bmassjerr2"))
    return (e1 - e2) / 2 / m


def passes(row: dict) -> bool:
    """Return True if the row holds a measured, positive mass with both errors."""
    if row["pl_bmassprov"] != "Mass" or row["pl_bmassjlim"].strip() not in ("0", "0.0"):
        return False
    if any(to_float(row[k]) is None for k in ("pl_bmassj", "pl_bmassjerr1", "pl_bmassjerr2")):
        return False
    return float(row["pl_bmassj"]) > 0


def main() -> None:
    """Fetch the PS rows, pick the most precise mass of each planet and write mass_most_precise.csv."""
    text = fetch_ps_rows()
    (HERE / "mass_ps_rows.csv").write_text(text)
    rows = list(csv.DictReader(text.splitlines()))
    comp = {r["pl_name"]: r for r in csv.DictReader(open(HERE / "pscomppars.csv"))}

    out_cols = [
        "pl_name",
        "mass_mjup",
        "err1_mjup",
        "err2_mjup",
        "frac_err",
        "reference",
        "pub_date",
        "default_flag",
        "n_rows_considered",
        "n_ps_rows_total",
        "comp_mass_mjup",
        "comp_frac_err",
        "diff_over_chosen_sigma",
    ]
    results = []
    for name in PLANETS:
        ps = [r for r in rows if r["pl_name"] == name]
        ok = [r for r in ps if passes(r)]
        c = comp[name]
        cm = to_float(c["pl_bmassj"])
        cfe = frac_err(c) if passes({**c, "pl_bmassjlim": "0"}) else None
        if not ok:
            print(f"NO PASSING ROW: {name} ({len(ps)} PS rows)")
            results.append(
                {
                    "pl_name": name,
                    "n_rows_considered": 0,
                    "n_ps_rows_total": len(ps),
                    "comp_mass_mjup": cm,
                    "comp_frac_err": cfe,
                }
            )
            continue
        # smallest fractional error first; for equal errors the newer date, then default row
        best = min(ok, key=lambda r: (frac_err(r), [-ord(ch) for ch in pub_date(r)], -int(r["default_flag"] or 0)))
        m = float(best["pl_bmassj"])
        sigma = (float(best["pl_bmassjerr1"]) - float(best["pl_bmassjerr2"])) / 2
        results.append(
            {
                "pl_name": name,
                "mass_mjup": m,
                "err1_mjup": best["pl_bmassjerr1"],
                "err2_mjup": best["pl_bmassjerr2"],
                "frac_err": frac_err(best),
                "reference": ref_text(best["pl_refname"]),
                "pub_date": pub_date(best),
                "default_flag": best["default_flag"],
                "n_rows_considered": len(ok),
                "n_ps_rows_total": len(ps),
                "comp_mass_mjup": cm,
                "comp_frac_err": cfe,
                "diff_over_chosen_sigma": (cm - m) / sigma if cm is not None else None,
            }
        )
    with open(HERE / "mass_most_precise.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out_cols)
        w.writeheader()
        w.writerows(results)
    for r in results:
        print(
            {
                k: r.get(k)
                for k in (
                    "pl_name",
                    "mass_mjup",
                    "frac_err",
                    "reference",
                    "pub_date",
                    "n_rows_considered",
                    "comp_mass_mjup",
                    "comp_frac_err",
                    "diff_over_chosen_sigma",
                )
            }
        )


if __name__ == "__main__":
    main()
