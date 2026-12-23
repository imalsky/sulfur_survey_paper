"""Stage 3 and Stage 4 of HAT-P-12b MIRI from the kept Stage 2 images, in a frozen copy of the reduction code.
arm.py NAME HALF_WIDTH full|run|bg [inject]     full: Eureka! ff_outlier True; run: every pixel, 5 sigma from its running median of 21
integrations; bg: production (background pixels only). inject: the real transit made 200 ppm deeper in the images."""
import os, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np

name, hw, clean = sys.argv[1:4]; inject = 'inject' in sys.argv[4:]
SRC = Path('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_firstread/std'); ROOT = Path('/scratch/imalsky/miri_method/steps/ap') / name
T = 'HAT-P-12b_MIRI_LRS'; P = ROOT / 'data/inhouse_reductions' / T
assert not ROOT.exists(), ROOT
(P / 'mirimage').mkdir(parents=True); (P / 'logs').mkdir()
shutil.copytree(SRC / 'code', ROOT / 'code', ignore=shutil.ignore_patterns('__pycache__'))
for n in ('miri_blank_skies', 'published_spectra', 'reduction_reference_files'): (ROOT / 'data' / n).symlink_to((SRC / 'data' / n).resolve())
(ROOT / 'records').symlink_to((SRC / 'records').resolve()); (P / 'mirimage/Stage2').symlink_to(SRC / 'data/inhouse_reductions' / T / 'mirimage/Stage2')
f = ROOT / 'code/reduction_pipeline/templates/miri/S3.ecf'; s = f.read_text()
s = re.sub(r'(?m)^spec_hw\s+5', f'spec_hw             {hw}', s); s = re.sub(r'(?m)^isplots_S3\s+1', 'isplots_S3          0', s)
if clean != 'bg': s = re.sub(r'(?m)^ff_outlier\s+False', 'ff_outlier          True', s)
f.write_text(s)

sys.path.insert(0, str(ROOT / 'code/reduction_pipeline')); os.chdir(ROOT / 'code/reduction_pipeline')
sys.path.append('/scratch/imalsky/miri_err_review')
import reduce
from eureka.S3_data_reduction import miri, s3_reduce
from scipy.ndimage import median_filter
assert str(reduce.PRODUCTS).startswith(str(ROOT)), reduce.PRODUCTS

if inject:
    from rl import load, shape
    L = load('HAT-P-12b'); shipped = s3_reduce.b2f.convert_to_e
    def convert(data, meta, log):
        data, meta = shipped(data, meta, log); t = data.time.values.astype(float); q = shape(L, 6.9, t, np.median(L['prod'][:, 0]) * 1e-6)[0]
        F = data.flux.values; y = np.arange(F.shape[1]); side = abs(y - int(meta.src_ypos)) > 12; sky = np.nanmedian(F[:, side], 1)[:, None]
        G = sky + (F - sky) * np.exp(-2e-4 * q)[:, None, None]; near = abs(y - int(meta.src_ypos)) <= 11; F = F.copy(); F[:, near] = G[:, near]
        data['flux'] = data.flux.copy(data=F); print('injected 200 ppm; mean star flux change in transit %.1f ppm' % (1e6 * (np.exp(-2e-4 * q.max()) - 1))); return data, meta
    s3_reduce.b2f.convert_to_e = convert
shipped_ff = miri.flag_ff
def flag(data, meta, log):
    before = data.mask.values.copy()
    if clean == 'run':
        F = np.nan_to_num(data.flux.values); m = median_filter(F, (21, 1, 1), mode='nearest'); r = F - m; sg = 1.4826 * np.median(abs(r), 0); bad = abs(r) > 5 * sg
        data['mask'] = data.mask.copy(data=(before | bad).astype(before.dtype))
    else: data = shipped_ff(data, meta, log)
    new = np.logical_and(data.mask.values.astype(bool), np.logical_not(before.astype(bool)))
    np.save(ROOT / 'newmask.npy', np.stack([new[:, max(int(meta.src_ypos) - int(hw), 0):int(meta.src_ypos) + int(hw) + 1].sum((1, 2)), new.sum((1, 2))])); np.save(ROOT / 'newmask_px.npy', new.sum(0)); print('newly masked fraction', new.mean()); return data
miri.flag_ff = flag
reduce.run_stage(T, 'mirimage', 3)
reduce.run_stage(T, 'mirimage', 4, 'sci')
for d in P.rglob('figs'): shutil.rmtree(d)
print('arm done', name)
