"""Extra rungs after review.

HAT-P-12b SOSS: the 2x2x2 of orbit (Heinke Table A.1), LD (record Stagger) and clip (record keeps integrations
164-179, our spot window removes 165-180; only integration 0 out), each with our linear baseline, and the median
per-bin residual of the full record recipe.
WASP-166b SOSS: Mayo et al. 2025 record control files (Zenodo 14503925 zip, 2.1.4 constant-width S5 epf/ecf, read
in memory): t0 60309.39093268732, inc 87.77690843085097, a 11.067521144230552, u1 u2 free U(0, 1), manual_clip None.
usage: rungs2.py
"""
import numpy as np
import pandas as pd

import mylib as M

out = []


def run(t, d, name, v, **kw):
    dn, uu = M.fit_all(v, **kw)
    m, e, med = M.delta(dn, v["d_lsq"], v)
    resid = (dn - v["d_pub"]) * M.PPM
    r = dict(visit=f"{t}:{d}", case=name, offset=M.bar_offset(dn, v), change=m, change_err=e, median_change=med,
             median_resid=float(np.median(resid)))
    out.append(r)
    print(f"{t} {d} {name:30s} offset {r['offset']:+7.1f} change {m:+7.1f} +- {e:4.1f} median change {med:+7.1f} "
          f"median(ours-pub) {r['median_resid']:+7.1f}", flush=True)
    return dn


v = M.load("HAT-P-12b_SOSS", "order1")
print(f"HAT-P-12b SOSS base: median(ours_lsq - pub) {np.median((v['d_lsq'] - v['d_pub']) * M.PPM):+.1f}")
ob = dict(t0=60115.447938, per=3.21305751, a=11.69, inc=M.inc_from_b(11.69, 0.258))
ld = np.load(f"{M.DIR}/ld_hatp12b_record_stagger.npy")
rec_clip = [(0, 1)]
run("HAT-P-12b_SOSS", "order1", "orbit+clip", v, orbit=ob, clip=rec_clip)
run("HAT-P-12b_SOSS", "order1", "ld+clip", v, ld=ld, clip=rec_clip)
run("HAT-P-12b_SOSS", "order1", "orbit+ld+clip", v, orbit=ob, ld=ld, clip=rec_clip)
run("HAT-P-12b_SOSS", "order1", "all_record(+no slope)", v, orbit=ob, ld=ld, clip=rec_clip, slope=False)

v = M.load("WASP-166b_SOSS", "order1")
ob = dict(t0=60309.39093268732, per=5.44354215, a=11.067521144230552, inc=87.77690843085097)
run("WASP-166b_SOSS", "order1", "orbit_record", v, orbit=ob)
run("WASP-166b_SOSS", "order1", "clip_none", v, clip=[])
run("WASP-166b_SOSS", "order1", "orbit_record+ld_free", v, orbit=ob, ld="free")
run("WASP-166b_SOSS", "order1", "orbit_record+ld_free+clip_none", v, orbit=ob, ld="free", clip=[])
pd.DataFrame(out).to_csv(f"{M.DIR}/rungs2.csv", index=False)
