import numpy as np
meas = 2460543.0656
T0a, Pa = 2458658.74627, 4.074554          # Archive composite row
T0b, Pb = 2457000 + 2392.81470, 4.078668   # Borsato 2024 linear ephemeris (BTJD -> BJD)
for name, T0, P in (('Archive row (osculating P)', T0a, Pa), ('Borsato linear', T0b, Pb), ('Korth osculating', 2458658.7405, 4.07445)):
    E = (meas - T0) / P
    n = round(E)
    print(f'{name}: E={E:.3f} nearest epoch {n}, predicted {T0+n*P:.4f}, pred-meas = {(T0+n*P-meas)*24:+.1f} h')
print('dP =', Pb - Pa, 'd; x462 epochs =', 462 * (Pb - Pa) * 24, 'h')
