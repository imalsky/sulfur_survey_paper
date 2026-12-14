"""The survey's planet table: each case's archive name, data products and condensate.

A product is (group, visit, file written in the case folder, source). Sources:
  ("inhouse", "<Planet>/<group>")            the in-house Eureka! R100 reduction, scratch/reductions/<Planet>/spectra/<group>.txt
  ("zenodo", path under RAW)                 a BOWIE-ALIGN Eureka! R100 file, used as it is
  ("tbl" | "chubb" | "radica", path, lo, hi, keep)   a published spectrum (NIRISS SOSS or MIRI LRS), as published
  ("csv", repo path)                         a published spectrum already in the product format
System numbers, masses and UV files come
from the tables in scratch/survey_decisions/hosts_params, by the rules in the survey methodology document.
"""
from pathlib import Path

RAW = Path(__file__).resolve().parents[2] / "data/published_spectra/raw"
Z = "zenodo_23244472/transmission_spectra/"
GAP = 3.78  # um: between NRS1 and NRS2, to split a published G395H file by detector


def _ih(planet, *groups_visits):
    """In-house products: (group, visit) pairs, one file each."""
    return [(g, v, f"{g}_R100.csv", ("inhouse", f"{planet}/{g}")) for g, v in groups_visits]


def _bowie(name):
    return [("NRS1", "G395H", "G395H_NRS1_R100.csv", ("zenodo", f"{Z}{name}_Eureka_R100_nrs1.txt")),
            ("NRS2", "G395H", "G395H_NRS2_R100.csv", ("zenodo", f"{Z}{name}_Eureka_R100_nrs2.txt"))]


G395H = (("NRS1", "G395H"), ("NRS2", "G395H"))
G395H_2 = (("NRS1_v1", "G395H_v1"), ("NRS2_v1", "G395H_v1"), ("NRS1_v2", "G395H_v2"), ("NRS2_v2", "G395H_v2"))


def _p(case, spec, label, pl_name, host, products, mie=None, extra=""):
    return dict(case=case, spec=spec, label=label, pl_name=pl_name, host=host, products=products, mie=mie, extra=extra)


PLANETS = [
    _p("w39b", "wasp39b_all", "WASP-39b", "WASP-39 b", "WASP-39",
       [("NIRISS", "SOSS", "NIRISS_O1_R100.csv", ("csv", "data/cm24_wasp39b/NIRISS_O1_R100.csv")),
        ("NIRISS", "SOSS", "NIRISS_O2_R100.csv", ("csv", "data/cm24_wasp39b/NIRISS_O2_R100.csv")),
        *_ih("WASP-39b", *G395H_2),
        ("MIRI", "MIRI", "MIRI_LRS_Powell2024.csv", ("csv", "data/cm24_wasp39b/MIRI_LRS_Powell2024.csv"))],
       mie=("MgSiO3_amorph_sol-gel", "no condensate detected (Powell et al. 2024): MgSiO3, the default")),
    _p("hatp12b", "hatp12b_all", "HAT-P-12b", "HAT-P-12 b", "HAT-P-12",
       [("NIRISS", "SOSS", "NIRISS_SOSS.csv", ("tbl", "HAT-P-12b/HAT_P_12_b_3.10993_6155_3.tbl", 0, 99, None)),
        *_ih("HAT-P-12b", ("G395M", "G395M")),
        ("MIRI", "MIRI", "MIRI_LRS_CASCADe.csv", ("tbl", "HAT-P-12b/HAT_P_12_b_3.10993_6155_1.tbl", 0, 99, None))],
       mie=("MgSiO3_amorph_sol-gel", "no silicate feature (Heinke et al. 2026): MgSiO3, the default")),
    _p("hd209b", "hd209458b_all", "HD209458b", "HD 209458 b", "HD 209458",
       [*_ih("HD209458b", ("F322W2", "NIRCam_F322W2"), ("F444W", "NIRCam_F444W")),
        ("MIRI", "MIRI", "MIRI_LRS_Chubb2026.csv", ("chubb", "HD209458b/hd209_ExoTiC_tree_four_leaf_spectra.txt", 0, 99, None))],
       mie=("Mg2SiO4_amorph_sol-gel", "amorphous forsterite, the material of Chubb et al. 2026")),
    _p("w96b", "wasp96b_all", "WASP-96b", "WASP-96 b", "WASP-96",
       [("NIRISS", "SOSS", "NIRISS_SOSS_R300.csv", ("radica", "zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv", 0, 99, None)),
        *_ih("WASP-96b", *G395H)]),
    _p("w166b", "wasp166b_all", "WASP-166b", "WASP-166 b", "WASP-166",
       [("NIRISS", "SOSS", "NIRISS_SOSS_0p018um.csv", ("tbl", "WASP-166b/WASP_166_b_3.12399_5951_2.tbl", 0, 99, None)),
        *_ih("WASP-166b", ("G395M", "G395M"))]),
    _p("wasp94ab", "wasp94ab_all", "WASP-94Ab", "WASP-94 A b", "WASP-94 A",
       [("NIRISS", "SOSS", "NIRISS_SOSS.csv", ("tbl", "WASP-94Ab/WASP_94_A_b_3.11708_6047_1.tbl", 0, 99, None)),
        *_bowie("WASP-94Ab")]),
    _p("toi1130b", "toi1130b_all", "TOI-1130b", "TOI-1130 b", "TOI-1130",
       [("NIRISS", "SOSS", "NIRISS_SOSS_O1.csv", ("tbl", "TOI-1130b/TOI_1130_b_3.12513_6013_1.tbl", 0, 99, None)),
        *_ih("TOI-1130b", *G395H_2)]),
    _p("kepler12b", "kepler12b_all", "Kepler-12b", "Kepler-12 b", "Kepler-12",
       _ih("Kepler-12b", ("PRISM_v1", "PRISM_v1"), ("PRISM_v2", "PRISM_v2"))),
    _p("hd189b", "hd189733b_all", "HD189733b", "HD 189733 b", "HD 189733",
       _ih("HD189733b", ("F444W_v1", "NIRCam_1185_1"), ("F322W2_v1", "NIRCam_1633_4"), ("F444W_v2", "NIRCam_1633_5"),
           ("F322W2_v2", "NIRCam_1274_1"))),
    _p("wasp80b", "wasp80b_all", "WASP-80b", "WASP-80 b", "WASP-80",
       _ih("WASP-80b", ("F322W2", "NIRCam_F322W2"), ("F444W", "NIRCam_F444W"))),  # 1185 o2 and o103; the MIRI spectrum of Triantafillides et al. 2026 is not public
    _p("hatp26b", "hatp26b_all", "HAT-P-26b", "HAT-P-26 b", "HAT-P-26", _ih("HAT-P-26b", *G395H_2)),
    _p("wasp127b", "wasp127b_all", "WASP-127b", "WASP-127 b", "WASP-127", _ih("WASP-127b", *G395H)),
    _p("hatp1b", "hatp1b_all", "HAT-P-1b", "HAT-P-1 b", "HAT-P-1", _ih("HAT-P-1b", *G395H)),
    _p("ngts2b", "ngts2b_all", "NGTS-2b", "NGTS-2 b", "NGTS-2", _bowie("NGTS-2b")),
    _p("hatp30b", "hatp30b_all", "HAT-P-30b", "HAT-P-30 b", "HAT-P-30", _bowie("HAT-P-30b")),
    _p("wasp15b", "wasp15b_all", "WASP-15b", "WASP-15 b", "WASP-15", _bowie("WASP-15b")),
]
