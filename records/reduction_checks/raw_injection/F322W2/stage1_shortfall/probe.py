import numpy as np

D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work/"
o = np.load(D + "orig/dump/08_jump_sci.npy", mmap_mode="r")
i = np.load(D + "inj/dump/08_jump_sci.npy", mmap_mode="r")
ro = np.load(D + "orig/dump/09_ramp_fit_sci.npy")
ri = np.load(D + "inj/dump/09_ramp_fit_sci.npy")
go = np.load(D + "orig/dump/08_jump_gdq.npy", mmap_mode="r")
gi = np.load(D + "inj/dump/08_jump_gdq.npy", mmap_mode="r")
tg = 0.681
n = slice(40, 80)
c = 1000
for r in [30, 33, 34, 35, 36, 40, 45]:
    y = np.asarray(o[n, :, r, c], dtype=float)
    yi = np.asarray(i[n, :, r, c], dtype=float)
    cds = (y[:, -1] - y[:, 0]) / (3 * tg)
    t = np.arange(4) * tg
    tt = t - t.mean()
    uni = (y * tt).sum(1) / (tt**2).sum()
    print(
        r,
        "jwst %.2f cds %.2f uni %.2f" % (ro[n, r, c].mean(), cds.mean(), uni.mean()),
        "d jwst %.4f d cds %.4f d uni %.4f"
        % (
            (ri[n, r, c] - ro[n, r, c]).mean(),
            ((yi[:, -1] - yi[:, 0]) / (3 * tg)).mean() - cds.mean(),
            ((yi * tt).sum(1) / (tt**2).sum()).mean() - uni.mean(),
        ),
    )
print(
    "gdq values orig",
    np.unique(np.asarray(go[:, :, 5:64, 15:1709])),
    "inj",
    np.unique(np.asarray(gi[:, :, 5:64, 15:1709])),
)
print(
    "mean group values row 34 col 1000:",
    np.asarray(o[n, :, 34, c]).mean(0),
    "row 50:",
    np.asarray(o[n, :, 50, c]).mean(0),
)
