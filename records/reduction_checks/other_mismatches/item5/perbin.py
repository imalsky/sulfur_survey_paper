import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rv
st = rv.star("WASP-80 b"); w = rv.window_visits("WASP-80 b", 1185, 2); fit = rv.Fit(st, w)
edges = rv.r100_edges(2.45, 3.95); MODE = "JWST_NIRCam_F322W2"
def band(s): return np.array([rv.quad(s, a, b, MODE) for a, b in zip(edges[:-1], edges[1:])])
ref = band(rv.sld("mps1", st["mh"], st["teff"], st["logg"], "trilinear"))
ku = band(rv.sld("kurucz", st["mh"], st["teff"], st["logg"], "trilinear"))
kn = band(rv.sld("kurucz", st["mh"], st["teff"], st["logg"], "nearest"))
cen = np.sqrt(edges[:-1] * edges[1:]); d = ku - ref; dn = kn - ref
bias = np.array([fit.bias(t, f) for t, f in zip(ref, ku)])
print('bin centres um, kurucz_tri - mps1_tri: du1, du2, bias_ppm; (nearest du1, du2)')
for i in range(0, len(cen), 4):
    print(f'{cen[i]:.3f}  {d[i,0]:+.4f} {d[i,1]:+.4f}  {bias[i]:+7.1f}   ({dn[i,0]:+.4f} {dn[i,1]:+.4f})')
print('mean du1 du2', d.mean(0), 'nearest mean', dn.mean(0))
for lo, hi in ((2.45, 2.8), (2.8, 3.3), (3.3, 3.95)):
    m = (cen >= lo) & (cen < hi); print(f'{lo}-{hi} um: mean du1 {d[m,0].mean():+.4f} du2 {d[m,1].mean():+.4f}; bias {bias[m].mean():+.1f}')
