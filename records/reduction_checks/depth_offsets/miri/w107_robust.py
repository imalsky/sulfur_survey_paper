"""WASP-107b: the delta method on bins 0-31 only (the two last bins were re-gridded after the trace)."""
import pandas as pd
from lsqlib import OUT, PAPER, offset_change
R = PAPER + "/records/reduction_checks/miri_pass_bar_traces/wasp107b/"
b = pd.read_csv(OUT / "base_WASP-107b_MIRI_LRS.csv").iloc[:32]
for c, v in (("stage13/mcmc_ctrl", "stage13/mcmc_dyrek_s1"), ("stage13/mcmc_ctrl", "stage13/mcmc_dyrek_s1_fit"), ("mcmc_control", "mcmc_dyrek_all"), ("mcmc_control", "mcmc_ld_orb")):
    C = pd.read_csv(R + c + ".csv").iloc[:32]; V = pd.read_csv(R + v + ".csv").iloc[:32]
    print(v, {k: round(x, 1) for k, x in offset_change(b, V.depth, C.depth).items()})
