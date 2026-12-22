"""Element content of the saved posterior columns against the composition each row asked for.

    python element_check.py NAME [NAME ...]

The column of element X is the sum over layers of its mass-weighted share, x_X P / mu dlnP (constant gravity), divided by
that of H. C/H, N/H, O/H and S/H must scale as the row's own lnZ, c_o and s_o. The table gives each ratio over its asked
value: the median and the range that holds 99 % of the rows.
"""
import sys
from pathlib import Path

import numpy as np
import yaml
from vulcan_forward.vulcan_chem import select_network

HERE = Path(__file__).resolve().parent

cfg = yaml.safe_load((HERE / "runs" / sys.argv[1] / "vulcan_cfg.yaml").read_text())
select_network(cfg["network"], cfg["atom_list"])
from vulcan3 import composition as comp  # noqa: E402  (reads the network chosen above)

atoms = list(comp.atom_list)
count = np.asarray(comp.compo_array)
mass = np.asarray(comp.species_mass)
for name in sys.argv[1:]:
    run = HERE / "runs" / name
    c = yaml.safe_load((run / "vulcan_cfg.yaml").read_text())
    assert c["network"] == cfg["network"] and c["nz"] == cfg["nz"]
    r = np.load(run / "rows.npz")
    s = np.load(run / "spectra.npz") if (run / "spectra.npz").exists() else r
    src = s if "theta" in s.files else r  # an unfinished run's rows have no theta of their own
    n = len(src["theta"])
    th = {str(k): src["theta"][:n, i] for i, k in enumerate(src["names"])}
    p = np.geomspace(c["P_b"], c["P_t"], c["nz"])
    x = r["Y"][:n] / r["Y"][:n].sum(-1, keepdims=True)
    w = p / (x @ mass)
    col = np.einsum("nl,nla->na", w, x @ count)
    ratio = {a: col[:, atoms.index(a)] / col[:, atoms.index("H")] for a in "NSOC"}
    asked = {"N": c["N_H"] * np.exp(th["lnZ"]), "S": c["S_H"] * np.exp(th["lnZ"] + th["s_o"]), "O": c["O_H"] * np.exp(th["lnZ"]),
             "C": c["O_H"] * np.exp(th["lnZ"] + th["c_o"]) * c["C_H"] / c["O_H"]}
    out = []
    for a, want in asked.items():
        q = ratio[a] / want
        lo, mid, hi = np.quantile(q, [0.005, 0.5, 0.995])
        out.append(f"{a} {mid:.4f} [{lo:.4f}, {hi:.4f}]")
    print(f"{name:42s} rows {n:5d}  " + "  ".join(out), flush=True)
