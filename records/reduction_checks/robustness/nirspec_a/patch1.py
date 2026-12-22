import pathlib

p = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a/rlib.py")
s = p.read_text()


def rep(a, b):
    global s
    if a not in s:
        raise KeyError(a[:60])
    s = s.replace(a, b)


rep('wmask=h["mask_white"][()].astype(bool),',
    'wmask=h["mask_white"][()].astype(bool), cy=h["centroid_y"][()].astype(float), csy=h["centroid_sy"][()].astype(float),')
rep('ld_mode="fixed", ld_sigma=0.1, ramp=False, flat=False):', 'ld_mode="fixed", ld_sigma=0.1, ramp=False, flat=False, regs=None):')
rep('    steps = [ts for ts in steps if ts > t[0]]  # a step',
    '    R = [] if regs is None else [r[good] - np.mean(r[good]) for r in regs]\n    steps = [ts for ts in steps if ts > t[0]]  # a step')
rep('    free_ld = ld_mode in ("prior", "free")\n    if flat:',
    '    for j in range(len(R)):\n        names += [f"k{j}"]\n        x0 += [0.0]\n        lb += [-10.0]\n        ub += [10.0]\n    free_ld = ld_mode in ("prior", "free")\n    if flat:')
rep('        if flat:\n            base = p[1] + 0.0 * dt',
    '        for j in range(len(R)):\n            base = base + p[idx[f"k{j}"]] * R[j]\n        if flat:\n            base = p[1] + 0.0 * dt')
rep("    return sol.x[0] ** 2, 2 * sol.x[0] * srp, uu, chi2, nd",
    "    return sol.x[0] ** 2, 2 * sol.x[0] * srp, uu, chi2, nd, bool(free_ld and any(min(abs(uu[i]), abs(1 - uu[i])) < 1e-3 for i in (0, 1)))")
rep('n=np.array([o[4] for o in out]))', 'n=np.array([o[4] for o in out]),\n                n_ld_bound=int(sum(o[5] for o in out)))')
rep('    out["curv_ppm"] = b3[2] * span**2 / 4  # quadratic term from the band centre to its edge',
    '    cov3 = np.linalg.inv(B.T @ (B * w[:, None]))\n    chi3 = np.sum(w * (y - B @ b3) ** 2) / max(1, len(x) - 3)\n'
    '    out["curv_ppm"] = b3[2] * span**2 / 4  # quadratic term from the band centre to its edge\n'
    '    out["curv_err_ppm"] = np.sqrt(chi3 * cov3[2, 2]) * span**2 / 4\n    out["tilt_err_ppm"] = out["slope_err"] * span')
rep('        out["band_ppm"] = mb - mr\n',
    '        out["band_ppm"] = mb - mr\n        out["band_err_ppm"] = np.sqrt(chi3 * (1 / np.sum(w[inb]) + 1 / np.sum(w[~inb])))\n')
rep('        out["band_ppm"] = out["band_over_err"] = np.nan', '        out["band_ppm"] = out["band_over_err"] = out["band_err_ppm"] = np.nan')
p.write_text(s)
print("ok")
