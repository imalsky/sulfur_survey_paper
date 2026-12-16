"""Shift (dex) of O/H, S/O and C/O when quoted relative to the host instead of the Sun.

Host [X/H] values are typed in from the primary papers (see extensive_methods.md (What the papers on each planet did)).
Shift = -(host offset): O/H -> -[O/H]; S/O -> -([S/H]-[O/H]); C/O -> -([C/H]-[O/H]).
"""

import math

# host, source, [Fe/H], [C/H], [O/H], [S/H]  (None = not measured)
ROWS = [
    ("WASP-39", "Sun+2024", None, -0.119, 0.078, -0.074),
    ("WASP-39", "Biazzo+2022", 0.00, -0.16, None, 0.13),
    ("WASP-39", "Polanski+2022", -0.01, -0.04, 0.04, None),
    ("WASP-94A", "Sun 2026 (JEWELS I)", 0.397, 0.253, 0.189, 0.144),
    ("HD 209458", "Sun+2024", None, -0.079, 0.029, -0.107),
    ("HD 209458", "Kolecki&Wang 2022", -0.01, -0.14, -0.05, -0.03),
    ("HD 209458", "Polanski+2022", 0.05, 0.00, 0.13, None),
    ("HAT-P-26", "Sun+2026 (JEWELS II)", -0.071, 0.090, 0.156, -0.004),
    ("HAT-P-26", "Sun+2024", None, -0.004, 0.064, 0.386),
    ("HAT-P-26", "Biazzo+2022", 0.02, 0.12, 0.14, 0.08),
    ("HAT-P-26", "Kolecki&Wang 2022", 0.02, 0.05, -0.13, 0.15),
    ("HAT-P-26", "Polanski+2022", 0.02, 0.11, 0.24, None),
    ("HD 189733", "Sun+2024", None, 0.096, 0.122, 0.302),
    ("HD 189733", "Kolecki&Wang 2022", -0.12, 0.10, 0.07, -0.30),
    ("HD 189733", "Polanski+2022", 0.01, -0.12, -0.21, None),
    ("HAT-P-12", "Biazzo+2022", -0.25, -0.44, -0.17, None),
    ("HAT-P-12", "Sun+2024", None, None, -0.083, 0.406),
    ("HAT-P-30", "Biazzo+2022", 0.10, -0.04, -0.02, 0.15),
    ("WASP-166", "Polanski+2022", 0.23, 0.15, 0.28, None),
    ("WASP-96", "Sun+2024", None, -0.027, 0.283, 0.031),
    ("HAT-P-1", "Sun+2024", None, 0.042, 0.206, 0.213),
    ("HAT-P-1", "Kolecki&Wang 2022", 0.01, 0.03, 0.09, -0.04),
    ("HAT-P-1", "Polanski+2022", 0.15, 0.07, 0.21, None),
    ("WASP-80", "Coria+2026", None, 0.05, -0.12, None),
]


def fmt(x):
    """Format a shift in dex with a sign, or a dash if it is not measured."""
    return "  --  " if x is None else f"{x:+.2f}"


print(f"{'host':10s} {'source':22s} {'dO/H':>6s} {'dS/O':>6s} {'dC/O':>6s}")
for host, src, fe, c, o, s in ROWS:
    d_oh = None if o is None else -o
    d_so = None if (s is None or o is None) else -(s - o)
    d_co = None if (c is None or o is None) else -(c - o)
    print(f"{host:10s} {src:22s} {fmt(d_oh):>6s} {fmt(d_so):>6s} {fmt(d_co):>6s}")

# WASP-39b interim result (vulcan-retrieval notes "Survey: wasp39b_all"), 16/50/84 %
for name, lo, med, hi in [
    ("S/O x solar", 1.13, 1.95, 2.81),
    ("O/H x solar", 5.98, 7.23, 9.34),
    ("C/O", 0.251, 0.333, 0.430),
]:
    a, b, c = (math.log10(v) for v in (lo, med, hi))
    print(f"WASP-39b {name}: -{b - a:.3f} / +{c - b:.3f} dex (mean half-width {(c - a) / 2:.3f})")
