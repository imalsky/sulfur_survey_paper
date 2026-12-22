"""Does Eureka! 1.4 Stage 5 start channel k+1 from channel k's fitted values?  Real Stage 4 light curves (TOI-1130b NRS1, survey
science grid), the driver's Stage 5 control files with fit_method [lsq] only; wraps s5_fit.fit_channel to print the start values
that the Parameters object holds on entry.  usage: carry_test.py TAG 'LIST_OF_CHANNELS_TO_FIT'"""
import sys, re, shutil, pathlib, numpy as np
HERE = pathlib.Path(__file__).resolve().parent
tag, chans = sys.argv[1], eval(sys.argv[2])
src = pathlib.Path('/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/TOI-1130b/ecf/nrs1/s5_sci_chunk00')
ecf_dir = HERE / f'ecf_{tag}'; ecf_dir.mkdir(exist_ok=True)
txt = (src / 'S5_toi1130b_nrs1.ecf').read_text()
rep = {'fit_method': '[lsq]', 'topdir': str(HERE / 'top') + '/', 'inputdir': 'nrs1/Stage4_sci/S4_2026-12-18_toi1130b_nrs1_run1/',
       'outputdir': f'out_{tag}/', 'skip_channels': str([c for c in range(30) if c not in chans]), 'isplots_S5': '0'}
out = []
for line in txt.splitlines():
    k = line.split()[0] if line.split() else ''
    out.append(f'{k}    {rep.pop(k)}' if k in rep else line)
assert not rep, rep
(ecf_dir / 'S5_toi1130b_nrs1.ecf').write_text('\n'.join(out) + '\n')
shutil.copy(src / 'S5_fit_par.epf', ecf_dir / 'S5_fit_par.epf')
np.random.seed(1000)
from eureka.S5_lightcurve_fitting import s5_fit
orig = s5_fit.fit_channel
def wrapped(meta, time, flux, channel, *a, **k):
    params = a[2]
    print(f'ENTER channel {channel}: rp={params.dict["rp"][0]!r} c0={params.dict["c0"][0]!r} c1={params.dict["c1"][0]!r} scatter_mult={params.dict["scatter_mult"][0]!r}', flush=True)
    return orig(meta, time, flux, channel, *a, **k)
s5_fit.fit_channel = wrapped
s5_fit.fitlc('toi1130b_nrs1', ecf_path=str(ecf_dir) + '/')
