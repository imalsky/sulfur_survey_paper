"""On what column scale does the time-constant excess live? Cross products of the two half-transit depths per column."""
import sys, numpy as np, cl
def hp(v, n, w=None):
    """High-pass: subtract a running quadratic of +-n columns."""
    k = np.arange(-n, n + 1); A = np.stack([k**0, k, k**2], 1); c = np.linalg.pinv(A)[0]; p = np.pad(v, n, mode="reflect", reflect_type="odd"); return v - np.convolve(p, c[::-1], "valid")
for p in (sys.argv[1:] or ["HD189733b", "HD209458b"]) if __name__ == "__main__" else []:
    d = cl.load(p); use = (d.wave > d.lo[0]) & (d.wave < min(d.hi[-1], 3.98)); F, w = d.F[use], d.wave[use]
    ref = float(d.epf["rp"]) ** 2; n = F / F.mean(1)[:, None]; mid = float(d.epf["t0"])
    P, f0 = cl.filt(d, [np.interp(3.2, d.mid, d.ld[:, q]) for q in (0, 1)], ref); oot = f0 > 1 - 1e-6
    full, Pf = cl.depths(d, F, w, ref)
    a, Pa = cl.depths(d, F, w, ref, (d.t < mid) | oot); b, Pb = cl.depths(d, F, w, ref, (d.t >= mid) | oot)
    np.savez(cl.X + f"depth_{p}.npz", wave=w, x=d.x[use], full=full, a=a, b=b, counts=np.median(F, 1), P=Pf[0])
    # noise of the halves: residuals through the same filters, circularly shifted copies share nothing of the transit
    T = np.array([f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-(d.r1 or 5) * (d.t - d.t0start)), P * 0 + (f0 < 1)]).T
    res = n - n @ np.linalg.pinv(T).T @ T.T
    print(p, "columns", len(w), "median depth %.0f ppm, white error per column %.0f ppm, sd of column depths %.0f" % (np.median(full) * 1e6, np.median(np.sqrt((Pf**2).sum(1)) * res.std(1)) * 1e6, hp(full, 200).std() * 1e6))
    for nb in (1, 2, 4, 8, 16, 32):
        m = len(w) // nb * nb; g = lambda v: (v[:m].reshape(-1, nb) ).mean(1)
        for hw in (200,):
            A, B, FU = g(hp(a, hw)), g(hp(b, hw)), g(hp(full, hw))
            q = np.array([np.dot(g(hp((np.roll(res, s, 1) * Pf).sum(1), hw)), g(hp((np.roll(res, s, 1) * Pf).sum(1), hw))) for s in range(30, len(d.t) - 30, max(1, len(d.t) // 60))]) / len(A)
            ab = np.array([np.dot(g(hp((np.roll(res, s, 1) * Pa).sum(1), hw)), g(hp((np.roll(res, s, 1) * Pb).sum(1), hw))) for s in range(30, len(d.t) - 30, max(1, len(d.t) // 60))]) / len(A)
            print(f"   {nb:3d} cols: var of depth {FU.var()*1e12:8.0f}, noise {q.mean()*1e12:8.0f} +- {q.std()*1e12:5.0f}; half x half {np.mean(A*B)*1e12:7.0f}, noise {ab.mean()*1e12:6.0f} +- {ab.std()*1e12:5.0f} ppm2")
