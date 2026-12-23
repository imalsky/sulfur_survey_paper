"""The common rule (30 min trim, line, ramp, published process) on each visit: 200 ppm injected in the data, and simulated visits with known depth.
sim.py VISIT. Simulated noise: white + Matern-3/2 at each bin's posterior-mean amplitude and length, a ramp of the size measured in that bin, 200 ppm added depth."""
import sys, time
from prep import *
v = sys.argv[1]; T0 = time.time(); o = prep(v, .5, shifts=[]); r = fit(o, True, keep=True); nd = r.nd; D = 200e-6
Y = np.concatenate([o.Y - D * o.Q[:, [j]] for j in range(nd - 1)] + [o.Y - D * o.q0[:, None]], 1); a = fit(o, True, Y=Y)
got = [a.d[j + 1, 20 * j:20 * j + 20] - r.d[j + 1] for j in range(nd - 1)] + [a.d[0, -20:] - r.d[0]]; g = np.array(got); print(v, '200 ppm injected in the data: fake positions come back %.2f +- %.2f, at the real transit %.2f +- %.2f ppm' % (g[:-1].mean(), g[:-1].std(), g[-1].mean(), g[-1].std()), flush=True)
la, ll = np.log(r.grid[:, 1]), np.log(r.grid[:, 0]); A, R = np.exp(r.w.T @ la), np.exp(r.w.T @ ll); rng = np.random.default_rng(7); NS = 60; x = (o.t - o.t.mean()) / o.span; S = []; h = o.t - o.t[0]
for j in range(20):
    q = r.best[j, 2]; l = celerite2.GaussianProcess(kernel('mat', A[j], R[j]), t=o.t, yerr=1.); X = np.stack([o.q0, np.ones(o.n), x, np.exp(-q * h)], 1); K = l.apply_inverse(X); c = np.linalg.solve(X.T @ K, K.T @ o.Y[:, j]); base = X[:, 1:] @ c[1:]
    S.append(base[:, None] - D * o.q0[:, None] + o.sw[j] * l.dot_tril(rng.standard_normal((o.n, NS))))
S = np.stack(S, 2).reshape(o.n, -1); print('  kernel used: amplitude/white median %.3f, length min median %.1f' % (np.median(A), np.median(R) * 60))
for nm, kw in (('GP ramp', dict(ramp=True)), ('GP line only', dict(ramp=False)), ('white ramp', dict(ramp=True, white=True))):
    s = fit(o, targets=[0], Y=S, **kw); d, e = s.d[0].reshape(NS, 20), s.e[0].reshape(NS, 20); z = (d - 200) / e; mb = (d - 200).mean(0); sl = np.array([slope(d[i], e[i]) for i in range(NS)])
    print(f'  {nm:13s} depth less truth: mean {mb.mean():+.0f}+-{(d - 200).mean(1).std() / NS ** .5:.0f}, rms over bins of the bias {mb.std():.0f} ppm | pull rms {rms(z):.2f} mean {z.mean():+.2f}, |pull|<1 {np.mean(abs(z) < 1):.2f} | slope bias {sl[:, 0].mean():+.1f}+-{sl[:, 0].std() / NS ** .5:.1f}, pull {rms(sl[:, 0] / sl[:, 1]):.2f} | median error {np.median(e):.0f}', flush=True)
wide = fit(o, True, targets=[0], rates=np.geomspace(2, 200, 17) / 24); c = wide.d[0] - r.d[0]; print('  ramp rate bounds 2-200 per day instead of 5-100: depth %+.0f rms %.0f ppm, error x%.2f' % (c.mean(), c.std(), np.median(wide.e[0] / r.e[0])), f'{time.time() - T0:.0f} s')
