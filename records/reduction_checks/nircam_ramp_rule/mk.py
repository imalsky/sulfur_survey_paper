"""CHANGES files for shift.py: ramp less line on the visits fitted with a line, line less ramp on HD 189733b."""
import sys; from argparse import Namespace; import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks"); import spotcube
for name, short in {"gj3470b_full": "GJ3470b", "wasp80b_full": "WASP-80b", "hd189733b_wide+hd189733b_more": "HD189733b"}.items():
    run, _ = spotcube.load(name, Namespace(data=None, add=[], soss=False)); o = run.obs; L = ["group,wl_lo,wl_hi,dppm,escale"]
    for g in ("F322W2", "F444W"):
        z = np.loadtxt(f"/home/imalsky/tmp/claude-7011/-home-imalsky-VULCAN-Project/20c05fdd-7ab8-5de7-9745-29dcb471898a/scratchpad/recipe/J_ramp/ramp_{short}_{g}.csv", delimiter=",", skiprows=1)
        for i in np.flatnonzero(run.g == g):
            m = (o["wl_lo"][i] + o["wl_hi"][i]) / 2; k = np.argmin(abs(z[:, 0] - m)); assert abs(z[k, 0] / m - 1) < .004
            s = -1 if short == "HD189733b" else 1; L.append(f"{g},{o['wl_lo'][i]},{o['wl_hi'][i]},{s * (z[k, 2] - z[k, 1]):.2f},{(z[k, 4] / z[k, 3]) ** s:.4f}")
    open(f"/home/imalsky/tmp/claude-7011/-home-imalsky-VULCAN-Project/20c05fdd-7ab8-5de7-9745-29dcb471898a/scratchpad/recipe/J_ramp/changes_{short}.csv", "w").write("\n".join(L) + "\n")
