"""The survey's planet table: each case's archive name, data products and condensate.

A product is (group, visit, file written in the case folder, source). The visits are those of docs/methods.md "The 15
planets". Sources:
  ("inhouse", "<Planet>/<stem>")      our reduction: data/inhouse_reductions/<Planet>/spectrum/<stem>_R100.csv. The
                                      stems of modes the reduction driver does not write yet are set here, and the
                                      driver follows them
  ("tbl" | "chubb" | "radica" | "bell", path under RAW, lo, hi, keep)   a published NIRISS SOSS or MIRI LRS spectrum,
                                      used as published until our reduction of that mode passes (docs/methods.md "Data")
  ("csv", repo path)                  a published spectrum already in the product format
System numbers, masses and UV files come from the tables in records/planet_parameters, by the rules in docs/methods.md.
"""

from pathlib import Path

RAW = Path(__file__).resolve().parents[2] / "data/published_spectra/raw"
W80_MIRI = (
    "zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults/EurekaSpectra/"
    "Bell_WASP80b_LRS_spot.txt"
)
MGSIO3 = "MgSiO3_amorph_sol-gel"


def _ih(planet, *products):
    """In-house products: (group, visit, file stem) triples, one file each."""
    return [(g, v, f"{stem}_R100.csv", ("inhouse", f"{planet}/{stem}")) for g, v, stem in products]


def _g395h(visit):
    """Return the two G395H detectors of one visit, as `_ih` triples."""
    return (("NRS1", visit, "G395H_NRS1"), ("NRS2", visit, "G395H_NRS2"))


def _p(case, spec, label, pl_name, host, products, mie=None):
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


PLANETS = [
    _p(
        "w39b",
        "wasp39b_all",
        "WASP-39b",
        "WASP-39 b",
        "WASP-39",
        [
            ("NIRISS", "SOSS_1366_1", "NIRISS_O1_R100.csv", ("csv", "data/cm24_wasp39b/NIRISS_O1_R100.csv")),
            ("NIRISS", "SOSS_1366_1", "NIRISS_O2_R100.csv", ("csv", "data/cm24_wasp39b/NIRISS_O2_R100.csv")),
            *_ih(
                "WASP-39b",
                ("F322W2", "F322W2_1366_2", "F322W2"),
                *_g395h("G395H_1366_3"),
                ("PRISM", "PRISM_1366_4", "PRISM_NRS1"),
            ),
            ("MIRI", "MIRI_2783_1", "MIRI_LRS_Powell2024.csv", ("csv", "data/cm24_wasp39b/MIRI_LRS_Powell2024.csv")),
        ],
        mie=(MGSIO3, "no condensate detected (Powell et al. 2024): MgSiO3, the default"),
    ),
    _p(
        "wasp94ab",
        "wasp94ab_all",
        "WASP-94Ab",
        "WASP-94 A b",
        "WASP-94 A",
        [
            (
                "NIRISS",
                "SOSS_5924_4",
                "NIRISS_SOSS.csv",
                ("tbl", "WASP-94Ab/WASP_94_A_b_3.11708_6047_1.tbl", 0, 99, None),
            ),
            *_ih("WASP-94Ab", *_g395h("G395H_3154_1")),
        ],
    ),
    _p(
        "hd209b",
        "hd209458b_all",
        "HD209458b",
        "HD 209458 b",
        "HD 209458",
        [
            *_ih("HD209458b", ("F322W2", "F322W2_1274_2", "F322W2"), ("F444W", "F444W_1274_3", "F444W")),
            (
                "MIRI",
                "MIRI_2667_51",
                "MIRI_LRS_Chubb2026.csv",
                ("chubb", "HD209458b/hd209_ExoTiC_tree_four_leaf_spectra.txt", 0, 99, None),
            ),
        ],
        mie=("Mg2SiO4_amorph_sol-gel", "amorphous forsterite, the material of Chubb et al. 2026"),
    ),
    _p("hatp26b", "hatp26b_all", "HAT-P-26b", "HAT-P-26 b", "HAT-P-26", _ih("HAT-P-26b", *_g395h("G395H_1312_3"))),
    _p(
        "hd189b",
        "hd189733b_all",
        "HD189733b",
        "HD 189733 b",
        "HD 189733",
        _ih("HD189733b", ("F322W2", "F322W2_1633_4", "F322W2"), ("F444W", "F444W_1633_5", "F444W")),
    ),
    _p(
        "hatp12b",
        "hatp12b_all",
        "HAT-P-12b",
        "HAT-P-12 b",
        "HAT-P-12",
        [
            (
                "NIRISS",
                "SOSS_1281_3",
                "NIRISS_SOSS.csv",
                ("tbl", "HAT-P-12b/HAT_P_12_b_3.10993_6155_3.tbl", 0, 99, None),
            ),
            *_ih("HAT-P-12b", ("G395M", "G395M_1281_2", "G395M_NRS1")),
            (
                "MIRI",
                "MIRI_1281_1",
                "MIRI_LRS_CASCADe.csv",
                ("tbl", "HAT-P-12b/HAT_P_12_b_3.10993_6155_1.tbl", 0, 99, None),
            ),
        ],
        mie=(MGSIO3, "no silicate feature (Heinke et al. 2026): MgSiO3, the default"),
    ),
    _p("wasp15b", "wasp15b_all", "WASP-15b", "WASP-15 b", "WASP-15", _ih("WASP-15b", *_g395h("G395H_3838_4"))),
    _p("hatp30b", "hatp30b_all", "HAT-P-30b", "HAT-P-30 b", "HAT-P-30", _ih("HAT-P-30b", *_g395h("G395H_3838_5"))),
    _p(
        "w166b",
        "wasp166b_all",
        "WASP-166b",
        "WASP-166 b",
        "WASP-166",
        [
            (
                "NIRISS",
                "SOSS_2062_4",
                "NIRISS_SOSS_0p018um.csv",
                ("tbl", "WASP-166b/WASP_166_b_3.12399_5951_2.tbl", 0, 99, None),
            ),
            *_ih("WASP-166b", ("G395M", "G395M_2062_3", "G395M_NRS1")),
        ],
    ),
    _p(
        "w96b",
        "wasp96b_all",
        "WASP-96b",
        "WASP-96 b",
        "WASP-96",
        [
            (
                "NIRISS",
                "SOSS_2734_2",
                "NIRISS_SOSS_R300.csv",
                (
                    "radica",
                    "zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv",
                    0,
                    99,
                    None,
                ),
            ),
            *_ih("WASP-96b", *_g395h("G395H_4082_1")),
        ],
    ),
    _p(
        "kepler12b",
        "kepler12b_all",
        "Kepler-12b",
        "Kepler-12 b",
        "Kepler-12",
        _ih("Kepler-12b", ("PRISM_v1", "PRISM_3969_1", "PRISM_NRS1_v1"), ("PRISM_v2", "PRISM_3969_5", "PRISM_NRS1_v2")),
    ),
    _p(
        "toi1130b",
        "toi1130b_all",
        "TOI-1130b",
        "TOI-1130 b",
        "TOI-1130",
        [
            (
                "NIRISS",
                "SOSS_3385_4",
                "NIRISS_SOSS_O1.csv",
                ("tbl", "TOI-1130b/TOI_1130_b_3.12513_6013_1.tbl", 0, 99, None),
            ),
            *_ih("TOI-1130b", *_g395h("G395H_3385_2")),
        ],
    ),
    _p("ngts2b", "ngts2b_all", "NGTS-2b", "NGTS-2 b", "NGTS-2", _ih("NGTS-2b", *_g395h("G395H_3838_3"))),
    _p("hatp1b", "hatp1b_all", "HAT-P-1b", "HAT-P-1 b", "HAT-P-1", _ih("HAT-P-1b", *_g395h("G395H_5924_8"))),
    _p(
        "wasp80b",
        "wasp80b_all",
        "WASP-80b",
        "WASP-80 b",
        "WASP-80",
        [
            *_ih("WASP-80b", ("F322W2", "F322W2_1185_2", "F322W2"), ("F444W", "F444W_1185_103", "F444W")),
            ("MIRI", "MIRI_1177_1", "MIRI_LRS_Triantafillides2026.csv", ("bell", W80_MIRI, 0, 99, None)),
        ],
        mie=(MGSIO3, "a grey cloud only (Triantafillides et al. 2026): MgSiO3, the default"),
    ),
]
