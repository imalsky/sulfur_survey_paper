"""Deep frames of the visits with a predicted neighbour above 2 ppm; dashed lines are the predicted order-1 (red) and order-2 (orange) centres."""
import sys; exec(open(sys.argv[1] + "/predict.py").read().split("ED = ")[0].replace("import sys; ", "", 1))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
SP = pickle.load(open(O + "predict.pkl", "rb"))
f_, ax = plt.subplots(4, 1, figsize=(18, 17))
for a, v in zip(ax, ["WASP-96b", "WASP-39b", "TOI-1130b", "WASP-166b"]):
    fr = Frame(v); ny = fr.d.shape[0]; d = fr.d; ids, dx, dy, r, t = fr.off
    hp = d - np.nanmedian(d[:, 1300:1600]) * 0; m = np.nanpercentile(d, 99.5)
    a.imshow(np.arcsinh(hp / m * 4000), origin="lower", aspect="auto", cmap="gray", vmin=-2, vmax=6)
    for mm, i, te, rpi in fr_stars if False else SP[v]["stars"]:
        if mm < 2: continue
        x = np.arange(2048 + PADX)
        for o, c in ((1, "r"), (2, "orange")):
            X, Y = x + dx[i], fr.y[o] + dy[i] + fr.dy_t; q = (X > 0) & (X < 2048) & (Y > -8) & (Y < ny + 8); a.plot(X[q], Y[q], "--", c=c, lw=.8)
            if q.any(): a.text(X[q][len(X[q]) // 2], Y[q][len(X[q]) // 2], "%.0f/G%.1f" % (mm, r["phot_g_mean_mag"][i]), color="cyan", fontsize=8)
    a.set_xlim(0, 2047); a.set_ylim(0, ny); a.set_title(v)
plt.tight_layout(); plt.savefig(O + "overlay.png", dpi=75)
