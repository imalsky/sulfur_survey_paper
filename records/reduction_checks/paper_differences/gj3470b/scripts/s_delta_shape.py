"""Shape of the paired depth change of the background arms against ctrl (fitted depths of fit3), in 0.15 um blocks,
with the amplifier boundaries (columns 512, 1024, 1536) in wavelength. A per-amplifier background-model offset
that correlates with the transit gives steps at the boundaries; a smooth physical effect does not."""
import numpy as np
I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
w = np.loadtxt(f"{I}/logs/wavemap.csv", delimiter=",", skiprows=1)
col, wp = w[:, 0], w[:, 1]
print("amplifier boundaries (um):", [round(float(wp[col == c][0]), 3) for c in (512, 1024, 1536)])
E = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F322W2/nrcalong/bins_pub.txt")
wm = E.mean(1)
for tag, arms in (("c1535_c", ["PU_norow_opt", "PU0_f1_opt"]), ("c1535_b", ["PU0_opt", "PS_norow_opt", "Arow_nf_opt"]), ("c1535", ["PG0_opt", "E5_opt"])):
    D = np.load(f"{I}/logs/fit3_{tag}_depths.npy", allow_pickle=True).item()
    c = D["ctrl_opt|whole|theirLD"][0] if "ctrl_opt|whole|theirLD" in D else None
    for a in arms:
        key = [k for k in D if k.startswith(a + "|") and k.endswith("theirLD")][0]
        ref = D["ctrl_opt|" + key.split("|")[1] + "|theirLD"][0]
        d = D[key][0] - ref
        blocks = [d[(wm >= lo) & (wm < lo + 0.15)].mean() for lo in np.arange(2.45, 3.95, 0.15)]
        print(f"{tag} {key:28s} delta by 0.15 um block: {np.round(blocks, 0)}")
