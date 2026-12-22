"""Item 4 small test: how often does Powell (Eureka!'s lsq start, tol 1e-6) from a far (fresh epf) start reach an rp at which batman's
step-size search raises, compared with a start near the optimum (what carry-over from the previous channel gives)?
Synthetic WASP-39b-PRISM-like channels: 4-parameter limb darkening (record's channel 75 values), orbit of the record's white fit,
transit x quadratic time polynomial, Gaussian errors with a free multiplier; priors of the record's epf (rp N(0.148, 0.015),
c0 N(1, 0.05), c1, c2 N(0, 0.01)); scatter_mult free U(0.01, 10) as in the driver.  Counts exceptions "Convergence failure"."""
import sys, numpy as np, batman
from scipy.optimize import minimize
U = (0.4525988310113332, -0.16276418618517613, 0.05313140250786893, -0.012170403679751118)
PER, T0, INC, A = 4.0552765, 0.0, 87.7343983865513, 11.392833428949494
N, SIG = 1100, 2.5e-4
t = np.linspace(-0.16, 0.16, N)
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = T0, PER, 0.1467, A, INC, 0., 90.
p.limb_dark, p.u = 'nonlinear', list(U)
class Boom(Exception): pass
def model(x):
    rp, c0, c1, c2, sm = x
    p.rp = rp
    try:
        lc = batman.TransitModel(p, t).light_curve(p)
    except Exception as e:
        raise Boom(str(e))
    return lc * (c0 + c1 * t + c2 * t * t)
def make(y, e):
    def nlp(x):
        rp, c0, c1, c2, sm = x
        if sm <= 0: return 1e30
        m = model(x)
        ll = -0.5 * np.sum(((y - m) / (e * sm)) ** 2) - np.sum(np.log(e * sm))
        lp = -0.5 * (((rp - 0.148) / 0.015) ** 2 + (c0 - 1) ** 2 / 0.05 ** 2 + (c1 / 0.01) ** 2 + (c2 / 0.01) ** 2)
        return -(ll + lp)
    return nlp
def run(nlp, x0):
    try:
        r = minimize(nlp, x0, method='Powell', tol=1e-6)
        return 'ok', r.x
    except Boom as e:
        return 'boom', None
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
nt = int(sys.argv[2]) if len(sys.argv) > 2 else 40
fresh_fail = warm_fail = 0; rows = []
for i in range(nt):
    truth = np.array([rng.uniform(0.140, 0.152), 1 + rng.normal(0, 0.003), rng.normal(0, 0.01), rng.normal(0, 0.02), 1.0])
    y = model(truth) + rng.normal(0, SIG * 1.3, N); e = np.full(N, SIG)
    nlp = make(y, e)
    st_f, xf = run(nlp, np.array([0.148, 1.0, 0.0, 0.0, 1.0]))          # fresh: epf values, scatter_mult 1
    # warm start: the optimum of a neighbouring channel = truth of this channel perturbed by a typical channel-to-channel change
    x0w = truth + np.array([rng.normal(0, 0.002), rng.normal(0, 0.0005), rng.normal(0, 0.002), rng.normal(0, 0.004), 0.3])
    st_w, xw = run(nlp, x0w)
    fresh_fail += st_f == 'boom'; warm_fail += st_w == 'boom'
    rows.append((i, truth[0], st_f, st_w))
    print(i, f'rp_true {truth[0]:.4f} fresh {st_f} warm {st_w}', flush=True)
print(f'fresh-start failures {fresh_fail}/{nt}; warm-start failures {warm_fail}/{nt}')
