"""Step 2a: limb darkening. Stagger (Zhang et al. 2025 and Fu et al. 2024: ExoTiC-LD 3D Stagger, u1 fixed, u2 free
with a flat prior) against our MPS-ATLAS set 1 (fixed), each as one change from the least-squares baseline."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, PAPER, fit_all, line, load  # noqa: E402

LDDIR = f"{PAPER}/data/reduction_reference_files/exotic_ld_data"
MPS_FILE = f"{PAPER}/data/inhouse_reductions/HD189733b_F322W2/ecf/nrcalong/s4_pub/S4_mps1_interpolated_intensity.txt"
AA = 1e4
MODE = "JWST_NIRCam_F322W2"  # Eureka! 1.4 generate_LD.py extends only F444 and G395H throughputs

base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
lc = load()
lo, hi = lc["wave_low"] * AA, lc["wave_hi"] * AA


def quad(sld, mu_min=0.1):
    """Quadratic coefficients of each bin on the shipped F322W2 throughput."""
    return np.array([sld.compute_quadratic_ld_coeffs([a, b], MODE, mu_min=mu_min) for a, b in zip(lo, hi)])


mps_mus = np.flip(np.genfromtxt(MPS_FILE, skip_header=1, max_rows=1))
mps_rows = np.genfromtxt(MPS_FILE, skip_header=2, usecols=[0]) * AA
mps_int = np.flip(np.genfromtxt(MPS_FILE, skip_header=2)[:, 1:], axis=1)
mps = StellarLimbDarkening(
    ld_data_path=LDDIR, ld_model="custom", custom_wavelengths=mps_rows, custom_mus=mps_mus, custom_stellar_model=mps_int
)
u_mps = quad(mps)
print("MPS recomputed minus Stage 4 file: max |du| = %.2e" % np.abs(u_mps - lc["ld_quad"]).max())
stag = StellarLimbDarkening(-0.02, 5052, 4.49, "stagger", LDDIR)
u_stag = quad(stag)
u_stag0 = quad(stag, mu_min=0.0)
print(
    "u1 Stagger - MPS: %+.4f to %+.4f; u2: %+.4f to %+.4f"
    % (
        (u_stag - lc["ld_quad"])[:, 0].min(),
        (u_stag - lc["ld_quad"])[:, 0].max(),
        (u_stag - lc["ld_quad"])[:, 1].min(),
        (u_stag - lc["ld_quad"])[:, 1].max(),
    )
)

wave = base.wave.to_numpy()
d0, e0 = base.d_lsq.to_numpy(), base.e_emcee.to_numpy()
dp, ep = base.d_pub.to_numpy(), base.e_pub.to_numpy()
cases = {
    "stagger u1 fixed, u2 free (theirs)": dict(u=u_stag, fitkw=dict(fit_u2=True)),
    "stagger both fixed": dict(u=u_stag, fitkw={}),
    "stagger mu_min 0, u1 fixed, u2 free": dict(u=u_stag0, fitkw=dict(fit_u2=True)),
    "MPS u1 fixed, u2 free": dict(u=lc["ld_quad"], fitkw=dict(fit_u2=True)),
    "MPS both free": dict(u=lc["ld_quad"], fitkw=dict(fit_u1=True, fit_u2=True)),
}
res = {
    "wave": wave,
    "u1_mps": lc["ld_quad"][:, 0],
    "u2_mps": lc["ld_quad"][:, 1],
    "u1_stag": u_stag[:, 0],
    "u2_stag": u_stag[:, 1],
    "u1_stag0": u_stag0[:, 0],
    "u2_stag0": u_stag0[:, 1],
}
chi0 = fit_all(lc).chi2.to_numpy()
print(line("baseline (MPS fixed)", wave, d0, d0, e0, dp, ep))
for i, (name, c) in enumerate(cases.items()):
    r = fit_all(lc, u=c["u"], fitkw=c["fitkw"])
    d = r.depth.to_numpy()
    res[f"d{i}"] = d
    res[f"u2fit{i}"] = r["u2"] if "u2" in r else np.nan
    res[f"err{i}"] = r.depth_err
    dchi = r.chi2.to_numpy() - chi0
    print(
        line(
            name,
            wave,
            d,
            d0,
            e0,
            dp,
            ep,
            f"; chi2 - baseline {np.sum(dchi):+.1f} summed, {np.sum(dchi < 0)} "
            f"channels lower; median err {np.median(r.depth_err):.1f}",
        ),
        flush=True,
    )
pd.DataFrame(res).to_csv(f"{LOGS}/s2_ld.csv", index=False)
print("cases:", list(cases))
