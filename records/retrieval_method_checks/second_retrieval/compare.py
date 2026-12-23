"""Abundances of the simple second fit beside the main run's: python compare.py CASE ROWS_FOLDER CORRECTED_RUN"""
import json
import sys
from pathlib import Path

import numpy as np
import yaml
from vulcan_forward.vulcan_chem import select_network

HERE = Path(__file__).resolve().parent
case, rows, run = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
c = yaml.safe_load((rows / "vulcan_cfg.yaml").read_text())
select_network(c["network"], c["atom_list"])
from vulcan3 import composition as comp  # noqa: E402

from vulcan3 import chem_funs as cf  # noqa: E402
sp = list(cf.spec_list)
r, post = np.load(rows / "rows.npz"), np.load(run / "nautilus_posterior.npz")
names = [str(k) for k in post["param_names"]]
print(len(r["Y"]), post["theta"].shape)
j = names.index("lnZ")
pos = {tuple(np.round(t, 12)): i for i, t in enumerate(r["theta"][:, :3])}
idx = np.array([pos.get(tuple(np.round(t, 12)), -1) for t in post["theta"][:, :3]])
lw = post["log_w"]
w = np.where(np.isfinite(lw) & (idx >= 0), np.exp(lw - np.nanmax(lw)), 0)
w /= w.sum()
x = r["Y"][idx] / r["Y"][idx].sum(-1, keepdims=True)
p = np.geomspace(c["P_b"], c["P_t"], c["nz"]) / 1e6
atoms, count = list(comp.atom_list), np.asarray(comp.compo_array)
f = np.load(HERE / f"{case}_fit.npz")
wf = np.exp(f["log_w"] - f["log_w"].max())
wf /= wf.sum()
fn = [str(k) for k in f["names"]]


def q(v, w):
    i = np.argsort(v)
    return np.interp([0.16, 0.5, 0.84], np.cumsum(w[i]), v[i])


band = (p > 1e-4) & (p < 1e-2)
print("log10 mixing ratio [16, 50, 84 %]: simple fit | main fit, mean log over 0.1-10 mbar | at 0.1 mbar")
for g in ("H2O", "CO", "CO2", "CH4", "NH3", "HCN", "SO2", "H2S"):
    y = np.log10(x[:, :, sp.index(g)])
    print(f"{g:4s}", np.round(q(f['x'][:, fn.index(g)], wf), 2), "|", np.round(q(y[:, band].mean(1), w), 2), "|", np.round(q(y[:, np.argmin(abs(np.log(p / 1e-4)))], w), 2), "| linear mean", np.round(q(np.log10(x[:, :, sp.index(g)][:, band].mean(1)), w), 2))
G = {"H2O": (1, 0, 0, 2), "CO": (1, 1, 0, 0), "CO2": (2, 1, 0, 0), "CH4": (0, 1, 0, 4), "NH3": (0, 0, 0, 3), "HCN": (0, 1, 0, 1), "SO2": (2, 0, 1, 0), "H2S": (0, 0, 1, 2)}
SUN = {"O": c["O_H"], "C": c["C_H"], "S": c["S_H"]}


def ratios(v):
    h2 = (1 - sum(v.values())) / 1.19384
    n = np.array([sum(v[g] * G[g][k] for g in v) for k in range(4)])
    h = n[3] + 2 * h2
    return {"O/H": n[0] / h, "C/O": n[1] / n[0], "S/O": n[2] / n[0]}


a = ratios({g: 10 ** f["x"][:, fn.index(g)] for g in G})
b = ratios({g: 10 ** np.log10(x[:, :, sp.index(g)])[:, band].mean(1) for g in G})
th = {n: post["theta"][:, i] for i, n in enumerate(names)}
bulk = {"O/H": np.exp(th["lnZ"]) * c["O_H"], "C/O": np.exp(th["c_o"]) * c["C_H"] / c["O_H"], "S/O": np.exp(th["s_o"]) * c["S_H"] / c["O_H"]}
sol = {"O/H": 6.06e-4, "C/O": 1, "S/O": 1.7e-2 / 0.6 * 0.94}
print("solar numbers of the config", {k: c[k] for k in ("O_H", "C_H", "S_H")})
for k in a:
    print(k, "simple", np.array2string(q(a[k], wf), precision=4), "| main, same gases", np.array2string(q(b[k], w), precision=4), "| main, bulk", np.array2string(q(bulk[k], w), precision=4))
print("T simple", np.round(q(f["x"][:, 0], wf)), "effective", 1 / (wf**2).sum())
print("chi2: main", json.loads((run / "correction.json").read_text()).get("chi2"))
