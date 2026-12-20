"""The slope of ours minus CASCADe (ppm/um) split into its pieces, from lsq_screens.csv and mcmc_stats.csv.

usage: python -I decompose.py   (writes decomposition.csv)
Emcee where the ramp is fitted (lsq is biased there); lsq differences between linear-only variants otherwise.
The r1 bound is not sized: lsq with the ramp is 47 ppm/um off emcee on the control.
"""

import pandas as pd

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_miri_why/"
L = pd.read_csv(H + "lsq_screens.csv")
M = pd.read_csv(H + "mcmc_stats.csv")


def ls(v, ref="CASCADe"):
    return float(L[(L.variant == v) & (L.reference == ref)].slope_ppm_per_um.iloc[0])


def mc(v, ref="CASCADe"):
    return float(M[(M.ours == v) & (M.reference == ref)].slope_ppm_per_um.iloc[0])


rows = [
    ("production (exponential ramp, 6-integration trim), emcee", mc("HAT-P-12b_MIRI_LRS"), "total"),
    ("trim 200 and no exponential, emcee", mc("M_t200_lin"), "after the start-of-visit change"),
    ("start-of-visit model: emcee M_t200_lin minus production", mc("M_t200_lin") - mc("HAT-P-12b_MIRI_LRS"), "piece"),
    (
        "  of which: exponential off at trim 6 (earlier trace emcee noramp -129.6 minus 121.5)",
        -129.6 - 121.5,
        "sub-piece, not additive",
    ),
    (
        "  of which: trim 6 to 200 with no exponential (emcee M_t200_lin minus trace noramp)",
        mc("M_t200_lin") + 129.6,
        "sub-piece, not additive",
    ),
    ("r1 fixed at the white-light value (earlier trace emcee r1white)", 133.5 - 121.5, "piece, ramp kept"),
    ("free limb darkening (earlier trace emcee freeld)", 84.0 - 121.5, "piece, ramp kept"),
    ("trim 150 instead of 200 (lsq, no ramp)", ls("L_t150_lin") - ls("L_t200_lin"), "sensitivity"),
    ("trim 250 instead of 200 (lsq, no ramp)", ls("L_t250_lin") - ls("L_t200_lin"), "sensitivity"),
    ("trim 300 instead of 200 (lsq, no ramp)", ls("L_t300_lin") - ls("L_t200_lin"), "sensitivity"),
    ("Stagger instead of MPS1 limb darkening (lsq, trim 200)", ls("L_t200_lin_ld") - ls("L_t200_lin"), "piece"),
    ("TEATRO NIRSpec orbit a/R* 11.93, i 89.62 (lsq, trim 200)", ls("L_t200_lin_orbit") - ls("L_t200_lin"), "piece"),
    ("quadratic time term (lsq, trim 200)", ls("L_t200_quad") - ls("L_t200_lin"), "piece"),
    ("trace position and width (lsq, trim 200 quadratic)", ls("L_t200_quad_pos") - ls("L_t200_quad"), "piece"),
    ("CASCADe on the current map, not specwcs_0006 (h12_map_alt.log, emcee control)", 111.8 - 121.5, "piece"),
    ("TEATRO screen: production, emcee", mc("HAT-P-12b_MIRI_LRS", "TEATRO_screen"), "other reference"),
    ("TEATRO screen: trim 200 no exponential, emcee", mc("M_t200_lin", "TEATRO_screen"), "other reference"),
    ("TEATRO screen: trim 300 no exponential, lsq", ls("L_t300_lin", "TEATRO_screen"), "other reference"),
    ("TEATRO own rows (exact): production model, emcee T_control", mc("T_control", "TEATRO_rows"), "other reference"),
]
t = pd.DataFrame(rows, columns=["item", "slope_ppm_per_um", "kind"])
t.to_csv(H + "decomposition.csv", index=False)
print(t.round(1).to_string(index=False))
