import json, glob, numpy as np, sys
def load(pat):
    out = []
    for f in sorted(glob.glob(pat)):
        for l in open(f):
            if l.startswith('{'): out.append(json.loads(l))
    return out
for name, pat in (('TrES-4b R100', 'mc_tres_r100_n*.jsonl'), ('TrES-4b R400 (every 8th)', 'mc_tres_r400_n*.jsonl'), ('WASP-15b R100', 'mc_w15_r100_n*.jsonl')):
    R = load('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/item1/' + pat)
    if not R: continue
    rw = np.array([r['dppm_rw_minus_flat'] for r in R]); ch = np.array([r['dppm_prior_minus_flat'] for r in R])
    pubp = np.array([r['dppm_pub_minus_prior'] for r in R]); err = np.array([r['err_ppm'] for r in R]); rp = np.array([r['rp_pub'] for r in R])
    print(f'{name}: {len(R)} channels; depth error median {np.median(err):.0f} ppm, rp_pub {rp.min():.4f}-{rp.max():.4f}')
    print(f'   prior minus flat (reweighted flat chain): mean {rw.mean():+.2f} ppm, median {np.median(rw):+.2f}, rms {np.sqrt(np.mean(rw**2)):.2f}, min {rw.min():+.2f}, max {rw.max():+.2f}; as fraction of error: mean {np.mean(rw/err):+.4f}, max |{np.max(np.abs(rw/err)):.4f}|')
    print(f'   prior minus flat (two separate chains): mean {ch.mean():+.2f} +- {ch.std()/np.sqrt(len(ch)):.2f} ppm, rms {np.sqrt(np.mean(ch**2)):.2f}')
    print(f'   published rp^2 minus my with-prior median: mean {pubp.mean():+.2f} +- {pubp.std()/np.sqrt(len(pubp)):.2f} ppm, rms {np.sqrt(np.mean(pubp**2)):.1f} ppm = {np.sqrt(np.mean((pubp/err)**2)):.3f} of an error')
    w = np.array([r['wav'] for r in R]); o = np.argsort(w); s = np.polyfit(w[o], rw[o], 1)[0]
    print(f'   slope of the pull with wavelength: {s:+.2f} ppm/um')
