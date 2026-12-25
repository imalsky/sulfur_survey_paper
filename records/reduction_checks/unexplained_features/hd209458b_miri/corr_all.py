"""MIRI correction per planet by 0.25 um bin: after-reset signal (measured on the ramps, correct_reset.csv) and count-rate loss (calibration stars, calfit2.py), both as what must be added to the depth, ppm."""
exec(open("astars.py").read().split('if __name__')[0]); import pandas as pd
ed = np.arange(5, 10.01, .25); T = pd.read_csv("evidence/correct_reset.csv"); out = {}
for v, k in (("HD209458b", "HD209458"), ("WASP-80b", "WASP80"), ("WASP-107b", "WASP107"), ("WASP-39b", "WASP39"), ("HAT-P-12b", "HATP12")):
    t = T[T.iloc[:, 0] == v]; F = rate(k, ed)[0]; dep = t["full"].mean(); L = {tag: p * a / 100 * (F / 2e4)**p * dep for tag, a, p in (("p1", 1.40, 1.), ("p125", 1.07, 1.25), ("p2", .56, 2.))}; rs = np.polyval(np.polyfit(ed[:-1] - 7, (t.cfull - t["full"]).to_numpy(), 3), ed[:-1] - 7)
    out[v] = dict(wl=ed[:-1] + .125, F=F, reset=rs, reset_raw=(t.cfull - t["full"]).to_numpy(), **L); print(v, f"depth {dep:.0f}, rate {np.round(F[[0, 4, 8, 12, 16]] / 1e3, 1)}k\n   reset", np.round(rs).astype(int), "\n   loss, power 1   ", np.round(L["p1"]).astype(int), "\n   loss, power 1.25", np.round(L["p125"]).astype(int), "\n   loss, power 2   ", np.round(L["p2"]).astype(int))
np.save("/scratch/imalsky/unknowns/bfe/corr_all.npy", out, allow_pickle=True)
