"""For each one-setting variant: does its change from the base follow the paper's difference from the base? share 1 = the whole change is wanted. direction.py [BASE]"""
import glob, os, sys
sys.argv, base = [sys.argv[0], "base"], (sys.argv[1:] or ["base"])[0]
ref = base
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/wlc5.py").read())
arms = [os.path.basename(p) for p in glob.glob(W + "fast/*") if glob.glob(p + "/data/inhouse_reductions/LTT9779b/nrs2/Stage4_pub/**/*LCData.h5", recursive=True)]
C = {a: flat(curve("fast/" + a)[1][i - 1470]) for a in arms}
r = rf - C[ref]; print(f"paper minus {ref}: {r.std():.1f} ppm rms")
out = []
for a in arms:
    c = C[a] - C[ref]
    if c.std() < 1: continue
    q = np.corrcoef(c, r)[0, 1]; out.append((q * len(i) ** .5, a, c.std(), q, q * r.std() / c.std(), (rf - C[a]).std()))
for z, a, s, q, b, left in sorted(out, reverse=True): print(f"{a:10s} change {s:6.1f}  correlation {q:+.2f} ({z:+.1f} sigma)  share {b:+.2f}  left {left:.1f}")
