"""Do the grey offsets of the calibration stars follow brightness? An even loss would look like the leftover MIRI offset of HD 209458b."""
import contextlib, io, sys; sys.argv = ["x"]
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_count_rate/measure.py"; __file__ = P
with contextlib.redirect_stdout(io.StringIO()): exec(open(P).read())
NB = len(EDGES) - 1; yrs = lambda v: (date.fromisoformat(str(F[f"date/{v}"])) - date(2022, 6, 1)).days / 365.25
def fit(use, grey, power=1., prior=.01, sig=BAND_ERROR, tau=SETTLING_YEARS):
    names = sorted({str(F[f"calspec/{v}"]) for v in use}); M = 2 + 2 * NB + len(names); A, Y, W = [], [], []
    for v in use:
        y = np.log(rates[v] / F[f"photons/{v}"])
        for b in np.flatnonzero(rates[v] <= BRIGHTEST): r = np.zeros(M); r[0] = -(rates[v][b] / RATE)**power; r[1] = -np.log(rates[v][0] / 1e4) if grey else 0; r[2 + b] = 1; r[2 + NB + b] = 1 - np.exp(-yrs(v) / tau); r[2 + 2 * NB + names.index(str(F[f"calspec/{v}"]))] = 1; A.append(r); Y.append(y[b]); W.append(1 / sig)
    for k in range(len(names)): A.append(np.eye(1, M, 2 + 2 * NB + k)[0]); Y.append(0); W.append(1 / prior)
    A, Y, W = map(np.array, (A, Y, W)); N = (A * W[:, None]).T @ (A * W[:, None]); q = np.linalg.pinv(N) @ (A * W[:, None]).T @ (Y * W); C = np.linalg.pinv(N); return q, C, names, (((Y - A @ q) * W)**2).sum()
for grey in (False, True):
    q, C, names, c = fit(stars, grey); print("\nwith a loss even in wavelength, d ln(response) = -g ln(rate)" if grey else "\nno even loss", f"chi2 {c:.1f}, linear loss {100 * q[0]:.2f} +- {100 * C[0, 0]**.5:.2f} %", f"g = {100 * q[1]:.2f} +- {100 * C[1, 1]**.5:.2f} %" if grey else "")
    for k, n in enumerate(names): v = [x for x in stars if str(F[f"calspec/{x}"]) == n]; print(f"  {v[0]:9s} {[str(F[f'date/{x}']) for x in v]} rate at 5.1 um {rates[v[0]][0] / 1e3:5.1f}k  star offset {100 * q[2 + 2 * NB + k]:+.2f} %  raw level (ln rate/photons, 8-10 um) {100 * np.mean([np.log(rates[x] / F[f'photons/{x}'])[12:].mean() for x in v]):.2f}")
