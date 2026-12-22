for f in ('prior_pull_mcmc.py','w15_mcmc.py'):
    s=open(f).read()
    s=s.replace("""        rec[f'u1_{k}']""" if f=='prior_pull_mcmc.py' else """        rec[f'u2_{k}']""",
"""        if not prior:
            wgt = np.exp(-0.5 * ((rp - 0.09) / 0.01) ** 2); o = np.argsort(rp ** 2); cw = np.cumsum(wgt[o]) / wgt.sum()
            rec['dep_rw'] = float((rp ** 2)[o][np.searchsorted(cw, 0.5)])   # flat chain reweighted by the prior
            rec['dep_flat_sd_mean'] = float(np.std(rp ** 2) / np.sqrt(len(rp) / 80))
"""+("""        rec[f'u1_{k}']""" if f=='prior_pull_mcmc.py' else """        rec[f'u2_{k}']"""),1)
    s=s.replace("    rec['dppm_prior_minus_flat'] =","    rec['dppm_rw_minus_flat'] = (rec['dep_rw'] - rec['dep_flat']) * 1e6\n    rec['dppm_prior_minus_flat'] =")
    open(f,'w').write(s)
