"""Write the 1000 bar copies of today's survey chemistry configs (the spec's own config is the 100 bar side).

Usage (from the vulcan-retrieval root): python scratch/tint_floor/make_inputs.py
Only P_b, nz and the atmosphere file change. The file gains 11 rows below 100 bar at its own spacing; their
temperatures are extrapolated in log P and are not used, because the retrieval forward sets T from the Guillot profile.
"""

from pathlib import Path

import numpy as np

OUT = Path("scratch/tint_floor/configs")
N_EXTRA = 11  # rows per decade of the survey's atmosphere files
NZ_1000 = 110  # 10 layers per decade, as nz 100 over 100 bar to 1e-8 bar
for planet in ("w39b", "hatp12b"):
    src = Path(f"data/survey/{planet}/{planet}_survey.yaml")
    text = src.read_text()
    atm = Path(f"data/survey/{planet}/atm_{planet}_survey.txt")
    lines = atm.read_text().splitlines()
    tab = np.loadtxt(atm, skiprows=2)
    assert abs(tab[0, 0] - 1e8) < 1 and np.all(tab[:, 2] == 1e9), atm
    step = np.log10(tab[0, 0] / tab[1, 0])
    slope = (tab[0, 1] - tab[1, 1]) / step
    k = np.arange(N_EXTRA, 0, -1)
    rows = [f"{tab[0, 0] * 10 ** (step * i):.4E}\t{tab[0, 1] + slope * step * i:.1f}\t 1.000E+09" for i in k]
    assert float(rows[0].split()[0]) >= 1e9
    out_atm = OUT / f"atm_{planet}_1000bar.txt"
    out_atm.write_text("\n".join(lines[:2] + rows + lines[2:]) + "\n")
    for old, new in (
        (f"atm_file: {atm}", f"atm_file: {out_atm}"),
        ("\nnz: 100 ", f"\nnz: {NZ_1000} "),
        ("\nP_b: 1.0e+08", "\nP_b: 1.0e+09"),
    ):
        assert text.count(old) == 1, (src, old)
        text = text.replace(old, new)
    (OUT / f"{planet}_survey_1000bar.yaml").write_text(text)
    print(planet, "rows", len(rows), "deepest", rows[0].split()[0], "dyn/cm^2")
