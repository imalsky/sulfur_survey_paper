"""Steady-state columns of the W39b and HD189 configs: the CPU port on daw against the GPU route on a NAS GH200."""

import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
sys.path.insert(0, "/home/imalsky/.claude/skills/scientific-plotting")
import numpy as np
from sciplot import CYC, DASH_KW, INK, legend, panels, pastel

HERE = Path(__file__).resolve().parent
SPECIES = ("H2O", "CO", "CO2", "CH4", "SO2", "H2S")
VMR_MIN = 1e-12  # the comparison's floor (compare_vul.py)


def load(path):
    """Return the pressure (bar), species names and mixing ratios of a saved steady-state column."""
    with open(path, "rb") as f:
        d = pickle.load(f)
    return np.asarray(d["atm"]["pco"]) / 1e6, list(d["variable"]["species"]), np.asarray(d["variable"]["ymix"])


fig, axes = panels(1, 2)
for ax, case, title in zip(axes, ("W39b", "HD189"), ("WASP-39b", "HD 189733b")):
    p, sp, cpu = load(HERE / f"cpu_{case}" / "output" / f"{case}.vul")
    p2, sp2, gpu = load(HERE / "nas" / f"{case}.vul")
    assert np.allclose(p, p2, rtol=1e-12) and sp == sp2
    lo, hi = 1.0, 0.0
    for i, s in enumerate(x for x in SPECIES if x in sp):
        k = sp.index(s)
        ax.plot(cpu[:, k], p, color=pastel(CYC[i]), lw=2.5, solid_capstyle="round", label=s)
        ax.plot(gpu[:, k], p, color=CYC[i], lw=1.2, **DASH_KW)
        lo = min(lo, cpu[:, k][cpu[:, k] > VMR_MIN].min())
        hi = max(hi, cpu[:, k].max(), gpu[:, k].max())
    if case == "HD189":  # the line styles, once: both panels draw them the same way
        ax.plot([], [], color=pastel(INK), lw=2.5, label="CPU (daw)")
        ax.plot([], [], color=INK, lw=1.2, label="GPU (NAS GH200)", **DASH_KW)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(max(lo, VMR_MIN), 10 ** np.ceil(np.log10(hi)))  # the decade above, so no line sits on the frame
    ax.set_ylim(p.max(), p.min())
    ax.set_xlabel(f"{title} volume mixing ratio")
    ax.set_ylabel("pressure (bar)")
    if case == "W39b":
        ax.legend(loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0))
    else:
        legend(ax)
fig.savefig(HERE / "columns_cpu_vs_gpu.png", dpi=300)
