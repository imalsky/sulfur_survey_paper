s=open('prior_pull_mcmc.py').read()
s=s.replace("""t = h[f'{det}_time'][:]; tm = t - t.mean()
""","""tall = h[f'{det}_time'][:]
""")
s=s.replace("""p.limb_dark, p.u = 'quadratic', [0.1, 0.1]
M = batman.TransitModel(p, t)
def lc(rp, u1, u2):
    p.rp = rp; p.u = [u1, u2]; return M.light_curve(p)
def invert(tmod):""","""p.limb_dark, p.u = 'quadratic', [0.1, 0.1]
def lc(rp, u1, u2):
    p.rp = rp; p.u = [u1, u2]; return M.light_curve(p)
def invert(tmod):""")
s=s.replace("""    y = h[f'{det}_light_curves'][i]; e = h[f'{det}_light_curves_err'][i]
    xi = invert(h[f'{det}_transit_models'][i])
    pol = h[f'{det}_polynom_models'][i]; c = np.polyfit(tm, pol, 1)
    full = h[f'{det}_full_models'][i]; s0""","""    fullall = h[f'{det}_full_models'][i]
    ok = np.isfinite(tall) & (fullall != 0)   # points the published fit dropped have model 0
    t = tall[ok]; tm = t - t.mean(); M = batman.TransitModel(p, t)
    y = h[f'{det}_light_curves'][i][ok]; e = h[f'{det}_light_curves_err'][i][ok]
    xi = invert(h[f'{det}_transit_models'][i][ok])
    pol = h[f'{det}_polynom_models'][i][ok]; c = np.polyfit(tm, pol, 1)
    full = fullall[ok]; s0""")
open('prior_pull_mcmc.py','w').write(s)
w=open('w15_mcmc.py').read()
w=w.replace("""t0all = h[f'{det}_time'][:]; ok = np.isfinite(t0all); t = t0all[ok]
tm = t - t.mean()
""","""tall = h[f'{det}_time'][:]
""")
w=w.replace("M = batman.TransitModel(p, t)\n","")
w=w.replace("""    y = h[f'{det}_light_curves'][i][ok]; e""","""    fullall = h[f'{det}_full_models'][i]
    ok = np.isfinite(tall) & (fullall != 0)   # points the published fit dropped have model 0
    t = tall[ok]; tm = t - t.mean(); M = batman.TransitModel(p, t)
    y = h[f'{det}_light_curves'][i][ok]; e""")
w=w.replace("full = h[f'{det}_full_models'][i][ok];","full = fullall[ok];")
w=w.replace("""        print("DBG", x0, np.isfinite(p0).all(), p0.std(0), file=sys.stderr)\n""","")
open('w15_mcmc.py','w').write(w)
