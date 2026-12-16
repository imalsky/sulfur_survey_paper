"""Host-relative shifts with propagated host errors (dex).

Values typed from primary papers (extensive_methods.md (What the papers on each planet did)).
"""

import math

# host, source, ([C/H], s), ([O/H], s), ([S/H], s); None = not measured
R = [
    ("WASP-39", "Sun+2024 (FEROS, S/N<100 per JEWELS)", (-0.119, 0.133), (0.078, 0.110), (-0.074, 0.141)),
    ("WASP-39", "Biazzo S + Polanski O (mixed)", None, (0.04, None), (0.13, 0.06)),
    ("WASP-39", "Biazzo S, O taken = [Fe/H] 0.00", None, (0.00, 0.07), (0.13, 0.06)),
    ("WASP-94A", "JEWELS I", (0.253, 0.057), (0.189, 0.062), (0.144, 0.042)),
    ("HD 209458", "Sun+2024", (-0.079, 0.050), (0.029, 0.040), (-0.107, 0.086)),
    ("HD 209458", "Kolecki&Wang 2022", (-0.14, 0.03), (-0.05, 0.02), (-0.03, 0.05)),
    ("HAT-P-26", "JEWELS II (S synth)", (0.090, 0.208), (0.156, 0.162), (-0.004, 0.077)),
    ("HAT-P-26", "Sun+2024 (EW, cool)", (-0.004, 0.112), (0.064, 0.174), (0.386, 0.212)),
    ("HAT-P-26", "Biazzo+2022", (0.12, 0.11), (0.14, 0.07), (0.08, 0.06)),
    ("HAT-P-26", "Kolecki&Wang 2022", (0.05, 0.03), (-0.13, 0.06), (0.15, 0.05)),
    ("HD 189733", "Sun+2024 (EW, cool)", (0.096, 0.095), (0.122, 0.044), (0.302, 0.164)),
    ("HD 189733", "Kolecki&Wang 2022", (0.10, 0.09), (0.07, 0.05), (-0.30, 0.08)),
    ("HAT-P-12", "Sun+2024 (EW, cool, S/N<100)", None, (-0.083, 0.295), (0.406, 0.197)),
    ("HAT-P-30", "Biazzo+2022", (-0.04, 0.03), (-0.02, 0.06), (0.15, 0.14)),
    ("WASP-96", "Sun+2024 (S/N<100)", (-0.027, 0.217), (0.283, 0.206), (0.031, 0.230)),
    ("HAT-P-1", "Sun+2024", (0.042, 0.182), (0.206, 0.089), (0.213, 0.113)),
    ("HAT-P-1", "Kolecki&Wang 2022", (0.03, 0.09), (0.09, 0.07), (-0.04, 0.10)),
]


def diff(a, b):
    """Return -(a - b) with the two errors added in quadrature, or None if either value is missing."""
    if a is None or b is None:
        return None
    s = None if (a[1] is None or b[1] is None) else math.hypot(a[1], b[1])
    return (-(a[0] - b[0]), s)


def f(x):
    """Format a shift with its error, or a dash if it is not available."""
    if x is None:
        return "     --      "
    return f"{x[0]:+.2f}" + ("" if x[1] is None else f" +- {x[1]:.2f}")


print(f"{'host':10s} {'source':38s} {'dS/O':>13s} {'dC/O':>13s}")
for h, src, c, o, s in R:
    print(f"{h:10s} {src:38s} {f(diff(s, o)):>13s} {f(diff(c, o)):>13s}")
print("WASP-96 stellar C/O from Sun+2024: 0.55 x 10^(C-O) =", round(0.55 * 10 ** (-0.027 - 0.283), 2))
