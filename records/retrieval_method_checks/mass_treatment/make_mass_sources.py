"""Write mass_sources.csv: each sample planet's mass from each source, and its distance from the builder's value.

Reads records/planet_parameters/{mass_most_precise,mass_ps_rows,pscomppars}.csv and the Mass column of the
methods.md sample table. The JWST-paper rows are typed in from the paper texts (arXiv number, then
file:line; the files are listed in records/planet_papers/papers.csv).
Run: python3 -I make_mass_sources.py
"""

import csv
import html
import math
import re
from pathlib import Path

PAPER = Path(__file__).resolve().parents[3]
PP = PAPER / "records/planet_parameters"
OUT = Path(__file__).resolve().parent / "mass_sources.csv"
MEARTH_PER_MJUP = 317.83  # Earth masses per Jupiter mass

# name in the archive tables -> name in the methods.md table
PLANETS = {
    "WASP-39 b": "WASP-39b",
    "HD 209458 b": "HD 209458b",
    "HAT-P-26 b": "HAT-P-26b",
    "HD 189733 b": "HD 189733b",
    "HAT-P-12 b": "HAT-P-12b",
    "WASP-15 b": "WASP-15b",
    "HAT-P-30 b": "HAT-P-30b",
    "WASP-166 b": "WASP-166b",
    "WASP-96 b": "WASP-96b",
    "TOI-1130 b": "TOI-1130b",
    "NGTS-2 b": "NGTS-2b",
    "HAT-P-1 b": "HAT-P-1b",
    "WASP-80 b": "WASP-80b",
}

# Masses the planet's own JWST papers used in their retrievals: (value MJ, sigma MJ or None, how, source, where).
JWST = {
    "WASP-39 b": [
        (
            0.281,
            None,
            "fixed in ARCiS, CHIMERA, NEMESIS, PyratBay, TauREx (Powell et al. 2024, MIRI)",
            "value only",
            "arXiv:2407.07965 powell.txt:1208,1267,1336,1375,1417",
        ),
        (0.28, None, "fixed (Grubel et al., pRT)", "Faedi et al. 2011", "arXiv:2607.19579 hdo39.txt:901-902"),
        (
            0.281,
            0.032,
            "Gaussian prior on mass (Tada et al., ExoJAX)",
            "Mancini et al. 2018",
            "arXiv:2503.08988 tada25_w39chromatic.txt:1811,1848-1849",
        ),
    ],
    "HD 209458 b": [
        (
            0.73,
            0.0365,
            "uniform +-5 % about the literature mass (Maguire et al. 2026, pRT); sigma column = half-width",
            "literature value, not named in the table",
            "arXiv:2609.16834 maguire26_hd209limbs.txt:1694-1705",
        ),
    ],
    "HAT-P-12 b": [
        (
            0.201,
            0.011,
            "fixed (Heinke et al. 2026 ARCiS; Crouzet et al. 2025 ARCiS and TauREx)",
            "Mancini et al. 2018",
            "arXiv:2604.01219 heinke_raw.txt:484-487,2032; arXiv:2507.18722 crouzet25.txt:430-435,1555",
        ),
    ],
    "WASP-15 b": [
        (
            0.542,
            0.054,
            "Gaussian on gravity (Kirk et al. 2025 pRT, BeAR N(2.828,0.041) in log g); fixed in PLATON",
            "Bonomo et al. 2017",
            "arXiv:2410.08116 kirk25_w15.txt:614,919,926",
        ),
    ],
    "HAT-P-30 b": [
        (
            0.746,
            0.0205,
            "Gaussian on gravity (Claringbold et al. 2026 pRT; BeAR N(2.96,0.03) in log g)",
            "Bonomo et al. 2017",
            "arXiv:2601.13104 hatp30.txt:160-165,777-778,979-982",
        ),
        (
            0.711,
            0.028,
            "uniform 0.95-1.05 x Mp (Ahrer et al. 2026 survey, pRT); sigma column = published error",
            "Blazek et al. 2022",
            "arXiv:2612.07155 ahrer26_survey.txt:224,258",
        ),
    ],
    "WASP-166 b": [
        (
            0.101,
            0.005,
            "Gaussian prior on mass (Mayo et al. 2025: POSEIDON, TauREx, PLATON)",
            "Hellier et al. 2019",
            "arXiv:2501.00609 mayo25.txt:1076-1125,1141-1143,196",
        ),
    ],
    "TOI-1130 b": [
        (
            19.8 / MEARTH_PER_MJUP,
            None,
            "fixed at 19.8 Earth masses (Barat et al. 2026, pRT)",
            "Borsato et al. 2024",
            "arXiv:2605.02036 barat26.txt:364-365,877-878",
        ),
    ],
    "NGTS-2 b": [
        (
            0.74,
            0.13,
            "Gaussian on log g N(2.858,0.026) (Fairman et al. 2026, POSEIDON and pRT)",
            "Raynard et al. 2018",
            "arXiv:2603.18332 fairman26.txt:670-732,919",
        ),
    ],
    "HAT-P-1 b": [
        (
            0.525,
            None,
            "fixed, log g 2.82 (Ashtari et al. 2026, POSEIDON; SANSAR log g 2.824)",
            "McCreery et al. 2026",
            "arXiv:2608.28538 ashtari26.txt:2229-2300,2368-2369",
        ),
    ],
}
NOT_STATED = {
    "HAT-P-26 b": "Gressier et al. 2025 (TauREx, POSEIDON): no mass or gravity in the text or prior table "
    "(arXiv:2509.16082 gressier25.txt:528-560,1800-1850)",
    "HD 189733 b": "Fu et al. 2024 (CHIMERA, grid): no mass or gravity in the prior tables "
    "(arXiv:2407.06163 fu24_hd189.txt:1212-1221,2797-2830)",
    "WASP-96 b": "Radica et al. 2026, Taylor et al. 2023, Wang et al. 2026: not stated "
    "(arXiv:2604.05049 radica26.txt:721-990; taylor23.txt:440-700; wasp96pan.txt:805-808)",
    "WASP-80 b": "Bell et al. 2023 (Aurora): 17 free parameters, no gravity (arXiv:2309.04042 bell23.txt:522-529); "
    "Triantafillides et al. 2026: saved text has no method detail",
}


def read(name: str) -> list[dict[str, str]]:
    """Return the rows of a CSV in records/planet_parameters."""
    with open(PP / name, newline="") as fh:
        return list(csv.DictReader(fh))


def sym(e1: str, e2: str) -> float:
    """Return the mean of the upper and the absolute lower error."""
    return 0.5 * (abs(float(e1)) + abs(float(e2)))


def ref_text(s: str) -> str:
    """Return the reference text of an Archive refname or reflink field without its HTML."""
    return html.unescape(re.sub(r"<[^>]+>", "", s)).strip()


def methods_masses() -> dict[str, float]:
    """Return the Mass column of the methods.md sample table, by planet."""
    out = {}
    for line in (PAPER / "methods.md").read_text().splitlines():
        cells = [c.strip() for c in line.split("|")]
        if len(cells) > 3 and cells[1] in PLANETS.values():
            out[cells[1]] = float(cells[2])
    return out


def main() -> None:
    """Write one row per planet and source."""
    best = {r["pl_name"]: r for r in read("mass_most_precise.csv")}
    comp = {r["pl_name"]: r for r in read("pscomppars.csv")}
    ps = read("mass_ps_rows.csv")
    table = methods_masses()
    rows = []
    for pl, label in PLANETS.items():
        b = best[pl]
        m0, s0 = float(b["mass_mjup"]), sym(b["err1_mjup"], b["err2_mjup"])

        def row(source: str, m: float, s: float | None, ref: str, note: str, where: str) -> dict[str, str]:
            d = m - m0
            r = {
                "planet": label,
                "source": source,
                "mass_mjup": f"{m:.4g}",
                "sigma_mjup": "" if s is None else f"{s:.3g}",
                "frac_err": "" if s is None else f"{s / m:.3f}",
                "reference": ref,
                "minus_builder_mjup": f"{d:+.4f}",
                "over_builder_sigma": f"{d / s0:+.2f}",
                "over_combined_sigma": "" if s is None else f"{d / math.hypot(s0, s):+.2f}",
                "note": note,
                "where": where,
            }
            return r

        rows.append(
            row(
                "most_precise_builder",
                m0,
                s0,
                b["reference"],
                f"picked from {b['n_rows_considered']} measured rows of {b['n_ps_rows_total']}",
                "records/planet_parameters/mass_most_precise.csv",
            )
        )
        dflt = [r for r in ps if r["pl_name"] == pl and r["default_flag"] == "1"]
        for r in dflt:
            rows.append(
                row(
                    "archive_default_row",
                    float(r["pl_bmassj"]),
                    sym(r["pl_bmassjerr1"], r["pl_bmassjerr2"]),
                    ref_text(r["pl_refname"]),
                    f"pl_bmassprov {r['pl_bmassprov']}",
                    "records/planet_parameters/mass_ps_rows.csv",
                )
            )
        c = comp[pl]
        rows.append(
            row(
                "archive_composite",
                float(c["pl_bmassj"]),
                sym(c["pl_bmassjerr1"], c["pl_bmassjerr2"]),
                ref_text(c["pl_bmassj_reflink"]),
                f"pl_bmassprov {c['pl_bmassprov']}; methods.md table {table[label]:.3f} "
                f"({'equal' if abs(table[label] - float(c['pl_bmassj'])) < 5e-4 else 'DIFFERENT'})",
                "records/planet_parameters/pscomppars.csv",
            )
        )
        for m, s, how, ref, where in JWST.get(pl, []):
            rows.append(row("jwst_paper", m, s, ref, how, where))
        if pl in NOT_STATED:
            rows.append(
                {
                    "planet": label,
                    "source": "jwst_paper",
                    "mass_mjup": "",
                    "sigma_mjup": "",
                    "frac_err": "",
                    "reference": "",
                    "minus_builder_mjup": "",
                    "over_builder_sigma": "",
                    "over_combined_sigma": "",
                    "note": NOT_STATED[pl],
                    "where": "",
                }
            )
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
