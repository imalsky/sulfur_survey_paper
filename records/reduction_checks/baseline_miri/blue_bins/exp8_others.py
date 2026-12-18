"""Our current depths (Stage 5 MCMC, published grid) against all three published reductions, 20 bins 5-10 um,
after one weighted offset each; and the three published ones against each other (sorted by wavelength).
"""

import h5py, numpy as np, pandas as pd
import lcfit as L

e1 = pd.read_csv("exp1_split.csv")
c = pd.read_csv("exp6_chain.csv")
tot = np.array([c.iloc[0][f"b{i}_ppm"] for i in range(20)])
mc = tot + e1.pub.to_numpy()
import glob

emc = np.zeros(20)
for f in glob.glob(L.TOP + "mirimage/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
    tb = pd.read_csv(f).set_index("Parameter")
    ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
    emc[ch] = tb.loc["rp", "50th"] * (tb.loc["rp", "84th"] - tb.loc["rp", "16th"]) * 1e6
Z = L.Z + "Figure2_Spectra/spectra/"
sp = {"ours": (e1.wave.to_numpy() * 0 + np.arange(20) * 0.25 + 5.125, mc, emc)}
for n, key in (
    ("Eureka!-wasp-39b-spectrum.h5", "Eureka"),
    ("SPARTA-wasp39b-spectrum.h5", "SPARTA"),
    ("Tiberius-wasp-39b-spectrum.h5", "Tiberius"),
):
    with h5py.File(Z + n) as h:
        wv, dd, ee = h["wavelength"][()], h["dppm"][()], h["dppm_error"][()]
    o = np.argsort(wv)
    sp[key] = (wv[o], dd[o], ee[o])


def pair(na, nb):
    """Print the offset and post-offset residuals between the two named spectra on the 20 blue bins."""
    a, b = sp[na], sp[nb]
    ia = [int(np.argmin(np.abs(a[0] - x))) for x in np.arange(20) * 0.25 + 5.125]
    ib = [int(np.argmin(np.abs(b[0] - x))) for x in np.arange(20) * 0.25 + 5.125]
    da = a[1][ia] - b[1][ib]
    sg = np.hypot(a[2][ia], b[2][ib])
    w = 1 / sg**2
    off = np.sum(w * da) / np.sum(w)
    r = (da - off) / sg
    print(
        f"{na:8s}-{nb:8s} offset {off:+5.0f}  5.125..6.625 um post-offset/sigma {np.round(r[:7], 2)}  "
        f"median|r| 20 bins {np.median(np.abs(r)):.2f}"
    )


for p in (
    ("ours", "Eureka"),
    ("ours", "SPARTA"),
    ("ours", "Tiberius"),
    ("Eureka", "SPARTA"),
    ("Eureka", "Tiberius"),
    ("SPARTA", "Tiberius"),
):
    pair(*p)
print(
    "SPARTA/Tiberius wavelengths of the first 7:", np.round(sp["SPARTA"][0][:7], 3), np.round(sp["Tiberius"][0][:7], 3)
)
