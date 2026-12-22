"""Item 5: band-mean quadratic coefficients and the F322W2 depth bias of every Kurucz node near WASP-80 and of the MPS1 nodes beside it;
bias = fitted-with-node minus true depth where the truth is MPS1 trilinear at the star (as s1_kurucz.py in records/reduction_checks/ld_grids/review)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, rv
st = rv.star("WASP-80 b"); w = rv.window_visits("WASP-80 b", 1185, 2)
fit = rv.Fit(st, w); edges = rv.r100_edges(2.45, 3.95); MODE = "JWST_NIRCam_F322W2"
def band(s): return np.array([rv.quad(s, a, b, MODE) for a, b in zip(edges[:-1], edges[1:])])
ref = band(rv.sld("mps1", st["mh"], st["teff"], st["logg"], "trilinear"))
print('star', st['teff'], st['logg'], st['mh'])
rows = []
def one(g, mh, teff, logg):
    wl, mus, I = rv.read_node(g, mh, teff, logg)
    u = band(rv.sld(g, mh, teff, logg))
    b = np.array([fit.bias(t, f) for t, f in zip(ref, u)])
    k = np.argmin(abs(wl - 30000)); ratio = I[k, [3, 7, 12]] / I[k, 0]
    rows.append(dict(grid=g, mh=mh, teff=teff, logg=logg, u1=u[:, 0].mean(), u2=u[:, 1].mean(), bias_mean=b.mean(), tilt=b[-1] - b[0],
                     I01=ratio[2], I03=ratio[1], I07=ratio[0], nmu=len(mus)))
import glob
for g in ('kurucz', 'mps1'):
    for p in sorted(glob.glob(str(rv.DATA / g / 'MH*/teff*/logg*/*spectra.dat'))):
        parts = p.split('/'); mh = float(parts[-4][2:]); teff = int(parts[-3][4:]); logg = float(parts[-2][4:])
        if g == 'kurucz' and not (teff in (4000, 4250, 4500, 4750) and mh in (-0.3, -0.2, -0.1, 0.1, 0.2)): continue
        if g == 'mps1' and not (teff in (4100, 4200, 4300, 4400, 4500, 4600, 4700) and mh in (-0.3, -0.25, -0.2, -0.15, -0.1, -0.05, 0.0, 0.05, 0.1, 0.15, 0.2)): continue
        one(g, mh, teff, logg)
df = pd.DataFrame(rows); pd.set_option('display.width', 200); pd.set_option('display.max_rows', 200)
df.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nodes.csv'), index=False)
print(df.round(4).to_string(index=False))
