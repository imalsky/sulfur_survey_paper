import numpy as np, sys
z = np.load(sys.argv[1])
r = z["refmask"]
print("ref rows", np.where(r.all(1))[0], "ref cols", np.where(r.all(0))[0], "n ref", r.sum())
print("bad on ref rows 0-3 frac", z["bad"][:, :4].mean(), "sci ref rows median", np.nanmedian(z["sci"][:, :4]), "sci rows 100-120 median", np.nanmedian(z["sci"][:, 100:120]))
print("flat range rows 20-50", np.nanpercentile(z["flat"][20:50, 15:1709], [1, 50, 99]), "flat at ref rows", np.nanmedian(z["flat"][:4]))
print("shapes", z["sci"].shape, z["err"].shape, z["time"][:2])
