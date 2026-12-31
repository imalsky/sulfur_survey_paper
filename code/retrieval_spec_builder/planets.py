"""The survey's planet table: each case's archive name, data products and condensate.

A product is (group, visit, file written in the case folder, source). The visits are those of methods.md "The 13
planets". Sources:
  ("inhouse", "<target>/<stem>")      our reduction: data/inhouse_reductions/<target>/spectrum/<stem>_R100.csv
                                      (NIRCam and MIRI: <stem>_R100_total_err.csv, see `fit_suffix`), with
                                      the driver's target (targets.toml: the planet for NIRSpec G395, else
                                      <Planet>_<mode>) and stem <mode>_<DETECTOR> (compare.py)
  ("tbl" | "chubb" | "radica" | "bell", path under RAW, lo, hi, keep)   a published NIRISS SOSS or MIRI LRS spectrum
                                      (no case uses one: every mode is reduced in house, methods.md "Data")
  ("csv", repo path)                  a published spectrum already in the product format
System numbers, masses and UV files come from the tables in records/planet_parameters, by the rules in methods.md.
"""

from pathlib import Path
from typing import Any

RAW = Path(__file__).resolve().parents[2] / "records/published_spectra/raw"
MGSIO3 = "MgSiO3_amorph_sol-gel"
TOTAL_ERROR = "_total_err"  # file ending of the driver's extra_errors.py
SHARED_ERROR = "_shared_err"  # its file of the errors that all bins of a MIRI visit share
LONG_RUNS = ("hatp12b", "w107b")  # the two cases for gpu_long (72 h), which runs two jobs a user
# Star radii (solar radii, source) used in place of the Archive composite, whose value does not go with the planet mass
# the fit takes (reason and size: extensive_methods.md, "Two exceptions: TrES-4b" and "HAT-P-11b")
STAR_RADII = {
    "tres4b": (1.81, "Bonomo et al. 2017, the paper of the mass"),
    "hatp11b": (0.76, "Basilicata et al. 2024, the paper of the mass"),
}
# Orbit distances (AU, source) used in place of the most precise Archive a/R* times the star radius, which breaks
# Kepler's third law for this planet (reason and size: extensive_methods.md, "HAT-P-11b's distance")
ORBIT_DISTANCES = {
    "hatp11b": (0.0526, "Kepler's third law with 0.811 M_Sun, in place of the archive's value"),
}

Source = tuple[Any, ...]  # ("inhouse", ...), ("csv", ...) or (reader, path, lo, hi, keep): see the module docstring
Product = tuple[str, str, str, Source]  # (group, visit, file written, source)
Triple = tuple[str, str, str]  # (group, visit, file stem)


def fit_suffix(stem: str) -> str:
    """Return the ending of the file a fit reads: NIRCam and MIRI carry errors added to the light-curve fit's."""
    return TOTAL_ERROR if stem.startswith(("F322W2", "F444W", "MIRI_LRS")) else ""


def _ih(target: str, *products: Triple) -> list[Product]:
    """In-house products of one driver target: (group, visit, file stem) triples, one file each."""
    return [(g, v, f"{stem}_R100{fit_suffix(stem)}.csv", ("inhouse", f"{target}/{stem}")) for g, v, stem in products]


def _g395h(visit: str) -> tuple[Triple, Triple]:
    """Return the two G395H detectors of one visit, as `_ih` triples."""
    return (("NRS1", visit, "G395H_NRS1"), ("NRS2", visit, "G395H_NRS2"))


def _repeat(planet: str, n: int, visit: str) -> list[Product]:
    """Return the two G395H detectors of visit n of a planet seen more than once: each has its own offset and file."""
    return [
        (f"{det}_v{n}", visit, f"G395H_{det}_v{n}_R100.csv", ("inhouse", f"{planet}_visit{n}/G395H_{det}"))
        for det in ("NRS1", "NRS2")
    ]


def _nircam(planet: str, band: str, visit: str) -> list[Product]:
    """Return the in-house product of one NIRCam grism visit (target <Planet>_<filter>, long-wave detector)."""
    return _ih(f"{planet}_{band}", (band, visit, f"{band}_NRCALONG"))


def _soss(planet: str, visit: str, orders: int) -> list[Product]:
    """Return the in-house products of one NIRISS SOSS visit, orders 1 to `orders` (order 2 only where compared)."""
    return _ih(f"{planet}_SOSS", *[("NIRISS", visit, f"SOSS_ORDER{n}") for n in range(1, orders + 1)])


def _miri(planet: str, visit: str) -> list[Product]:
    """Return the in-house product of one MIRI LRS visit."""
    return _ih(f"{planet}_MIRI_LRS", ("MIRI", visit, "MIRI_LRS_MIRIMAGE"))


def _p(
    case: str,
    spec: str,
    label: str,
    pl_name: str,
    host: str,
    products: list[Product],
    mie: tuple[str, str] | None = None,
) -> dict[str, Any]:
    """One planet's entry: names, products and, for a planet with a MIRI bin, the Mie condensate and why it is used."""
    return {
        "case": case,
        "spec": spec,
        "label": label,
        "pl_name": pl_name,
        "host": host,
        "products": products,
        "mie": mie,
    }


# fmt: off
PLANETS: list[dict[str, Any]] = [
    _p("w39b", "wasp39b_all", "WASP-39b", "WASP-39 b", "WASP-39",
       [*_soss("WASP-39b", "SOSS_1366_1", 2), *_nircam("WASP-39b", "F322W2", "F322W2_1366_2"),
        *_ih("WASP-39b", *_g395h("G395H_1366_3")), *_miri("WASP-39b", "MIRI_2783_1")],
       mie=(MGSIO3, "no condensate detected (Powell et al. 2024): MgSiO3, the default")),
    _p("hd209b", "hd209458b_all", "HD209458b", "HD 209458 b", "HD 209458",
       [*_nircam("HD209458b", "F322W2", "F322W2_1274_2"), *_nircam("HD209458b", "F444W", "F444W_1274_3"),
        *_miri("HD209458b", "MIRI_2667_51")],
       mie=(MGSIO3, "a silicate cloud, Mg2SiO4 or a mix (Chubb et al. 2026): MgSiO3, the default")),
    _p("hatp26b", "hatp26b_all", "HAT-P-26b", "HAT-P-26 b", "HAT-P-26", _ih("HAT-P-26b", *_g395h("G395H_1312_3"))),
    _p("hd189b", "hd189733b_all", "HD189733b", "HD 189733 b", "HD 189733",
       [*_nircam("HD189733b", "F322W2", "F322W2_1633_4"), *_nircam("HD189733b", "F444W", "F444W_1633_5")]),
    _p("hatp12b", "hatp12b_all", "HAT-P-12b", "HAT-P-12 b", "HAT-P-12",
       [*_soss("HAT-P-12b", "SOSS_1281_3", 2), *_ih("HAT-P-12b", ("G395M", "G395M_1281_2", "G395M_NRS1")),
        *_miri("HAT-P-12b", "MIRI_1281_1")],
       mie=(MGSIO3, "no silicate feature (Heinke et al. 2026): MgSiO3, the default")),
    _p("wasp15b", "wasp15b_all", "WASP-15b", "WASP-15 b", "WASP-15",
       _ih("WASP-15b", *_g395h("G395H_3838_4"))),
    _p("hatp30b", "hatp30b_all", "HAT-P-30b", "HAT-P-30 b", "HAT-P-30",
       _ih("HAT-P-30b", *_g395h("G395H_3838_5"))),
    _p("w166b", "wasp166b_all", "WASP-166b", "WASP-166 b", "WASP-166",
       [*_soss("WASP-166b", "SOSS_2062_4", 1), *_ih("WASP-166b", ("G395M", "G395M_2062_3", "G395M_NRS1"))]),
    _p("w96b", "wasp96b_all", "WASP-96b", "WASP-96 b", "WASP-96",
       [*_soss("WASP-96b", "SOSS_2734_2", 2), *_ih("WASP-96b", *_g395h("G395H_4082_1"))]),
    _p("toi1130b", "toi1130b_all", "TOI-1130b", "TOI-1130 b", "TOI-1130",
       [*_soss("TOI-1130b", "SOSS_3385_4", 1), *_ih("TOI-1130b", *_g395h("G395H_3385_2"))]),
    _p("ngts2b", "ngts2b_all", "NGTS-2b", "NGTS-2 b", "NGTS-2", _ih("NGTS-2b", *_g395h("G395H_3838_3"))),
    _p("hatp1b", "hatp1b_all", "HAT-P-1b", "HAT-P-1 b", "HAT-P-1", _ih("HAT-P-1b", *_g395h("G395H_5924_8"))),
    _p("wasp80b", "wasp80b_all", "WASP-80b", "WASP-80 b", "WASP-80",
       [*_nircam("WASP-80b", "F322W2", "F322W2_1185_2"), *_nircam("WASP-80b", "F444W", "F444W_1185_103"),
        *_miri("WASP-80b", "MIRI_1177_1")],
       mie=(MGSIO3, "a grey cloud only (Triantafillides et al. 2026): MgSiO3, the default")),
    _p("w107b", "wasp107b_all", "WASP-107b", "WASP-107 b", "WASP-107",
       # NIRISS (1201/8) is reduced, since it helps to set the planet's orbit, but not fitted: no model without a star
       # term matches it (extensive_methods.md "Changes and data left out")
       [*_nircam("WASP-107b", "F322W2", "F322W2_1185_8"), *_nircam("WASP-107b", "F444W", "F444W_1185_9"),
        # NRS2 is not compared with a published spectrum (targets.toml not_compared), so only NRS1 is fitted
        *_ih("WASP-107b_G395H", ("NRS1", "G395H_1224_3", "G395H_NRS1")), *_miri("WASP-107b", "MIRI_1280_1")],
       mie=(MGSIO3, "silicate clouds detected (Dyrek et al. 2024): MgSiO3, the default")),
    _p("gj3470b", "gj3470b_all", "GJ 3470b", "GJ 3470 b", "GJ 3470",
       [*_nircam("GJ3470b", "F322W2", "F322W2_1185_16"), *_nircam("GJ3470b", "F444W", "F444W_1185_17")]),
    # Added on 26 Dec 2026 (extensive_methods.md "Extension of the sample, fixed before its fits")
    _p("tres4b", "tres4b_all", "TrES-4b", "TrES-4 b", "TrES-4", _ih("TrES-4b", *_g395h("G395H_3838_1"))),
    _p("hatp11b", "hatp11b_all", "HAT-P-11b", "HAT-P-11 b", "HAT-P-11",
       [*_repeat("HAT-P-11b", 1, "G395H_4105_2"), *_repeat("HAT-P-11b", 2, "G395H_4105_1")]),
    _p("ltt9779b", "ltt9779b_all", "LTT 9779b", "LTT 9779 b", "LTT 9779",
       [*_soss("LTT9779b", "SOSS_1201_2", 2), *_ih("LTT9779b", *_g395h("G395H_3231_1"))]),
]
# fmt: on
