"""Step chain from our depths to the published Eureka! depths, per bin, each as raw ppm, in published-error
units, and as its share of the post-offset residual (the step minus its pass-bar-weighted mean). Also the three
published reductions against each other, the ramp sensitivity (start trimmed), and the light-curve ratio
ours / record in time for the blue bins.
"""

import h5py
import numpy as np
import pandas as pd

import lcfit as L

e1 = pd.read_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp1_split.csv")
e2 = pd.read_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp2_recmodel.csv")
e4 = pd.read_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp4_recover_regs_fixpub.csv").iloc[:20]
now = {}
import glob

for f in glob.glob(L.TOP + "mirimage/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
    tb = pd.read_csv(f).set_index("Parameter")
    ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
    now[ch] = (
        tb.loc["rp", "50th"] ** 2 * 1e6,
        tb.loc["rp", "50th"] * (tb.loc["rp", "84th"] - tb.loc["rp", "16th"]) * 1e6,
    )
mc = np.array([now[i][0] for i in range(20)])
emc = np.array([now[i][1] for i in range(20)])
pub, epub = e1.pub.to_numpy(), e1.epub.to_numpy()
w = 1 / (emc**2 + epub**2)
steps = {
    "MCMC - LSQ (ours)": mc - e1.ours,
    "reduction: ours - record LCs (same fit)": e1.ours - e1.rec,
    "LD: fixed ExoTiC-LD -> record table free": e1.rec_ldfree - e1.rec,
    "orbit: ours -> record literature": e2.rec_litfree - e1.rec_ldfree,
    "record trace series (reconstructed)": e4.lc_regs - e2.rec_litfree,
    "rest: record sampler, starry, priors": e4.lc_regs - pub,
}
# sign: ours - pub = sum of the first five reversed... write as ours - pub = MCMC-LSQ + red - LD - orbit - series + rest
total = mc - pub
check = (
    steps["MCMC - LSQ (ours)"]
    + steps["reduction: ours - record LCs (same fit)"]
    - steps["LD: fixed ExoTiC-LD -> record table free"]
    - steps["orbit: ours -> record literature"]
    - steps["record trace series (reconstructed)"]
    + steps["rest: record sampler, starry, priors"]
)
assert np.allclose(total, check)
sign = {
    "MCMC - LSQ (ours)": 1,
    "reduction: ours - record LCs (same fit)": 1,
    "LD: fixed ExoTiC-LD -> record table free": -1,
    "orbit: ours -> record literature": -1,
    "record trace series (reconstructed)": -1,
    "rest: record sampler, starry, priors": 1,
}
off = np.sum(w * total) / np.sum(w)
print(f"ours (MCMC) - published: weighted offset {off:+.1f} ppm")
blue = [0, 1, 2, 3, 4]
hdr = "".join(f"{e1.wave[i]:>14.3f}" for i in blue)
print(f"{'part of ours - published (ppm; err units; post-offset err units)':58s}{hdr}   mean20  wmean")
rows = []
for n, s in [("total ours - published", total)] + [
    (n, sign[n] * v.to_numpy() if hasattr(v, "to_numpy") else sign[n] * v) for n, v in steps.items()
]:
    s = np.asarray(s, float)
    m = np.sum(w * s) / np.sum(w)
    cells = "".join(f"{s[i]:+6.0f};{s[i] / epub[i]:+.2f};{(s[i] - m) / epub[i]:+.2f}"[:14].rjust(14) for i in blue)
    print(f"{n:58s}{cells}   {s.mean():+6.0f} {m:+6.0f}")
    rows.append(dict(part=n, **{f"b{i}_ppm": s[i] for i in range(20)}, wmean=m))
pd.DataFrame(rows).to_csv(L.P + "records/reduction_checks/baseline_miri/blue_bins/exp6_chain.csv", index=False)

# published reductions against each other
Z = L.Z + "Figure2_Spectra/spectra/"
sp = {}
for n in ("Eureka!-wasp-39b-spectrum.h5", "SPARTA-wasp39b-spectrum.h5", "Tiberius-wasp-39b-spectrum.h5"):
    with h5py.File(Z + n) as h:
        keys = list(h.keys())
        sp[n.split("-")[0]] = {k: h[k][()] for k in keys}
for n, v in sp.items():
    print(n, {k: np.shape(x) for k, x in v.items()})
