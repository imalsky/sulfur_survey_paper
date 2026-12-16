"""Place the 13 survey planets against the SO2 shoreline of Crossfield et al. 2025, Figure 1.

Metallicity from mass: the figure's right axis (mass ticks 10, 30, 100, 300, 1000 Earth masses at 46.9, 14.1, 3.99,
1.45, 0.66 x solar, read from a 400 dpi render), interpolated in log-log. Shoreline: the dashed 1 ppm line traced
by trace_shoreline.py. Masses (the Archive composite), radii, Teq, Teff: the sample table of methods.md.
Every placement is a figure read, not a measurement.

Usage: placement.py OUT_CSV
"""

import csv
import sys

import numpy as np

MJ_ME = 317.83
G_J = 24.79  # m/s^2 at 1 MJ, 1 RJ (equatorial)
tick_m = np.log10([10, 30, 100, 300, 1000])
tick_z = np.log10([46.9, 14.1, 3.99, 1.45, 0.66])
# shoreline Z (x solar) at Teq, from trace_shoreline.py output (traced, 0-6 px from a traced column)
# 840-850 K are left out: there the trace jumped to a marker; the line itself reads 7.3-7.6 from 810 to 1000 K.
shore_t = np.array(
    [810, 820, 830, 860, 900, 958, 1000, 1149, 1202, 1273, 1288, 1347, 1450, 1500, 1600, 1635, 1650, 1750]
)
shore_z = np.array(
    [7.72, 7.61, 7.50, 7.30, 7.33, 7.42, 7.47, 8.72, 9.09, 9.62, 9.76, 10.58, 14.32, 15.92, 19.40, 20.84, 21.34, 25.09]
)

rows = [  # planet, mass MJ, radius RJ, Teq, Teff, methods.md line, Fig. 1 label
    ("WASP-39b", 0.281, 1.28, 1149, 5485, 38, "labelled, SO2 detection; marker at about 4.5 x solar"),
    ("HD 209458b", 0.730, 1.39, 1451, 6091, 40, "labelled, no SO2 seen; marker at about 2.0 x solar"),
    (
        "HAT-P-26b",
        0.070,
        0.63,
        993,
        5079,
        41,
        "labelled, SO2 detection; marker at about 48 x solar, near the 10 Earth-mass tick, not at its mass",
    ),
    ("HD 189733b", 1.130, 1.13, 1202, 5052, 42, "labelled, no SO2 seen; marker at about 1.2 x solar"),
    ("HAT-P-12b", 0.211, 0.96, 958, 4650, 43, "not labelled"),
    ("WASP-15b", 0.540, 1.41, 1650, 6300, 44, "labelled, no SO2 seen; marker at about 2.4 x solar"),
    ("HAT-P-30b", 0.830, 1.44, 1635, 6304, 45, "not labelled"),
    ("WASP-166b", 0.101, 0.63, 1273, 6050, 46, "labelled, no SO2 seen; marker at about 13 x solar"),
    ("WASP-96b", 0.480, 1.20, 1288, 5540, 47, "not labelled"),
    ("TOI-1130b", 0.062, 0.33, 831, 4360, 49, "not labelled"),
    ("NGTS-2b", 0.740, 1.59, 1649, 6478, 50, "not labelled"),
    ("HAT-P-1b", 0.525, 1.32, 1347, 5980, 51, "not labelled"),
    ("WASP-80b", 0.538, 1.00, 824, 4143, 52, "not labelled"),
]
out = sys.argv[1]
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(
        [
            "planet",
            "Teq_K",
            "host_Teff_K",
            "mass_MJ",
            "mass_Mearth",
            "gravity_m_s2",
            "gravity_over_grid",
            "Z_from_mass_x_solar",
            "shoreline_Z_at_Teq_x_solar",
            "Z_over_shoreline",
            "side",
            "fig1_marker",
            "source_line",
        ]
    )
    text = {  # the paper's own words on a labelled survey planet
        "WASP-39b": "; SL:1007-1013 says 'within or near to' the shoreline, though the marker is below the line",
        "HAT-P-26b": "; SL:1007-1013 'within or near to' the shoreline",
        "WASP-166b": "; SL:1025-1031 'All four lie above the SO2 shoreline' (VMR about 10 ppm)",
        "HD 209458b": "; SL:70-95 label only",
        "HD 189733b": "; SL:70-95 label only; SL:112-114 H2S without SO2",
        "WASP-15b": "; SL:70-95 label only; kirk25_w15.txt:49-53 reports SO2 evidence and at least 15 x solar",
    }
    for name, m, r, teq, teff, line, lab in rows:
        me = m * MJ_ME
        g = G_J * m / r**2
        z = 10 ** np.interp(np.log10(me), tick_m, tick_z)
        zs = np.interp(teq, shore_t, shore_z)
        ratio = z / zs
        if ratio > 1.25:
            side = "SO2-rich (above line)"
        elif ratio < 0.75:
            side = "SO2-poor (below line)"
        else:
            side = "on the line, within the read error"
        w.writerow(
            [
                name,
                teq,
                teff,
                f"{m:.3f}",
                f"{me:.1f}",
                f"{g:.2f}",
                f"{g / 4.58:.2f}",
                f"{z:.1f}",
                f"{zs:.1f}",
                f"{ratio:.2f}",
                side,
                lab,
                "SL=so2_shoreline.txt:97-101,1005-1006; Fig. 1 (page 2) read [I]" + text.get(name, ""),
            ]
        )
print(open(out).read())  # side and ratio are [I]: figure reads
