"""Best saved WASP-107b row after each light-curve refit of refit.py, with the production errors and the refit's."""

import numpy as np
import rows

z = np.load(rows.HERE / "refit.npz")
for label, data in (
    ("final spectra", rows.CHECKS / "newdata_final"),
    ("with the MIRI test spectrum", rows.HERE / "spectra"),
):
    run = rows.load(data)
    ok = np.isfinite(run.sig)
    g = run.g[ok]
    print(f"\n{label}", {str(x): int((g == x).sum()) for x in run.groups})
    for c, name in enumerate(z["cases"]):
        for own in (False, True):
            chi2, r = rows.fit(run, ok, *rows.refitted(run, z, c, own))
            i = int(np.argmin(chi2))
            parts = " ".join(f"{x} {(r[i][g == x] ** 2).sum():.0f}" for x in run.groups)
            print(
                f"  {name:32s} {'own errors ' if own else 'same errors'} chi2 {chi2[i]:.0f}/{ok.sum()} {parts} row {i}"
            )
