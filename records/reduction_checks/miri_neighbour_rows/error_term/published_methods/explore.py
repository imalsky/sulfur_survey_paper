"""Facts of each visit: time available, fake-dip counts, residual correlation between bins, beta against bin size."""
from lib import *
MS = (1, 2, 5, 10, 15, 20, 30, 40)
for v in VISITS:
    V = Visit(v); X, nt, nn, _ = V.design(); B = V.bases(nt, nn, [0]); d, e, q = white(X, V.Y, B, nt, nn, V.ramp); R, _ = residual(X, V.Y, B[0], q[0], nt, nn, V.ramp)
    n = [int((V.short == w).sum()) for w in (.25, .5, 1.)]; dtm = V.dt * 60; b = beta_raw(R, dtm, MS)
    print(f'{v}: n {V.n} dt {V.dt*3600:.1f}s span {V.span:.2f}h T {V.dur:.2f}h oot {V.oot:.2f}h oot/T {V.oot/V.dur:.2f} short dips .25/.5/1h {n} bad xy {V.nbadxy} fake pos {V.pos}')
    for nm, g in (('blue', BLUE), ('red', RED)): print(f'  beta {nm}', dict(zip(MS, np.median(b[:, g], 1).round(2).tolist())))
    for mm in (1, 10):
        m = max(1, round(mm / dtm)); M = V.n // m; r = R[:M * m].reshape(M, m, 20).mean(1); C = np.corrcoef(r.T); off = C[np.triu_indices(20, 1)]; ev = np.linalg.eigvalsh(C)
        print(f'  {mm} min bins: correlation between bins mean {off.mean():.2f} neighbours {np.diag(C, 1).mean():.2f} blue-blue {C[:10,:10][np.triu_indices(10,1)].mean():.2f} red-red {C[10:,10:][np.triu_indices(10,1)].mean():.2f} | effective independent bins {20**2/(ev**2).sum():.1f} (white expects {20/(1+19/(M-6)):.1f})')
