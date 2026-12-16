"""Host-relative shifts with propagated host errors (dex). Values typed from primary papers (host_abundances.md)."""
import math

# host, source, ([C/H], s), ([O/H], s), ([S/H], s); None = not measured
R = [
    ("WASP-39", "Sun+2024 (FEROS, S/N<100 per JEWELS)", (-0.119, .133), (0.078, .110), (-0.074, .141)),
    ("WASP-39", "Biazzo S + Polanski O (mixed)", None, (0.04, None), (0.13, .06)),
    ("WASP-39", "Biazzo S, O taken = [Fe/H] 0.00", None, (0.00, .07), (0.13, .06)),
    ("WASP-94A", "JEWELS I", (0.253, .057), (0.189, .062), (0.144, .042)),
    ("HD 209458", "Sun+2024", (-0.079, .050), (0.029, .040), (-0.107, .086)),
    ("HD 209458", "Kolecki&Wang 2022", (-0.14, .03), (-0.05, .02), (-0.03, .05)),
    ("HAT-P-26", "JEWELS II (S synth)", (0.090, .208), (0.156, .162), (-0.004, .077)),
    ("HAT-P-26", "Sun+2024 (EW, cool)", (-0.004, .112), (0.064, .174), (0.386, .212)),
    ("HAT-P-26", "Biazzo+2022", (0.12, .11), (0.14, .07), (0.08, .06)),
    ("HAT-P-26", "Kolecki&Wang 2022", (0.05, .03), (-0.13, .06), (0.15, .05)),
    ("HD 189733", "Sun+2024 (EW, cool)", (0.096, .095), (0.122, .044), (0.302, .164)),
    ("HD 189733", "Kolecki&Wang 2022", (0.10, .09), (0.07, .05), (-0.30, .08)),
    ("HAT-P-12", "Sun+2024 (EW, cool, S/N<100)", None, (-0.083, .295), (0.406, .197)),
    ("HAT-P-30", "Biazzo+2022", (-0.04, .03), (-0.02, .06), (0.15, .14)),
    ("WASP-96", "Sun+2024 (S/N<100)", (-0.027, .217), (0.283, .206), (0.031, .230)),
    ("HAT-P-1", "Sun+2024", (0.042, .182), (0.206, .089), (0.213, .113)),
    ("HAT-P-1", "Kolecki&Wang 2022", (0.03, .09), (0.09, .07), (-0.04, .10)),
]


def diff(a, b):
    if a is None or b is None:
        return None
    s = None if (a[1] is None or b[1] is None) else math.hypot(a[1], b[1])
    return (-(a[0] - b[0]), s)


def f(x):
    if x is None:
        return "     --      "
    return f"{x[0]:+.2f}" + ("" if x[1] is None else f" +- {x[1]:.2f}")


print(f"{'host':10s} {'source':38s} {'dS/O':>13s} {'dC/O':>13s}")
for h, src, c, o, s in R:
    print(f"{h:10s} {src:38s} {f(diff(s, o)):>13s} {f(diff(c, o)):>13s}")
print("WASP-96 stellar C/O from Sun+2024: 0.55 x 10^(C-O) =", round(0.55 * 10 ** (-0.027 - 0.283), 2))
