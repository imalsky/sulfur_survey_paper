p='/scratch/imalsky/miri_method/steps/code/prep.py'; s=open(p).read()
s=s.replace("""    d, e = d if sel is None else d[sel], e if sel is None else e[sel]; return np.array([np.median(rel(d[:, i:i + 20], e[:, i:i + 20])) for i in range(0, d.shape[1], 20)])""",
"""    d, e = d if sel is None else d[sel], e if sel is None else e[sel]; out = []
    for i in range(0, d.shape[1], 20):
        k = i + np.flatnonzero(np.isfinite(d[:, i:i + 20]).all(0)); a, w = d[:, k], 1 / e[:, k] ** 2; m = (w * a).sum(1, keepdims=True) / w.sum(1, keepdims=True); out.append(np.median(np.sqrt((w * (a - m) ** 2).sum(1) / (len(k) - 1))))
    return np.array(out)""")
open(p,'w').write(s)
