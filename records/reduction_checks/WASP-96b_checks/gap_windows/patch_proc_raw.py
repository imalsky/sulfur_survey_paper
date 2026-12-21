"""One-off edit of proc_raw.py: add the jump= option (ramp | none | time)."""
p = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/proc_raw.py"
s = open(p).read()
old = "    jump = np.abs(dd - md[:, None]) > 10 * np.maximum(mad, 1.0)[:, None]\n"
new = '''    jmode = opt.get("jump", "ramp")
    if jmode == "ramp":
        jump = np.abs(dd - md[:, None]) > 10 * np.maximum(mad, 1.0)[:, None]
    elif jmode == "none":
        jump = np.zeros(dd.shape, bool)
    elif jmode == "time":
        # exoTEDRF jumpstep_in_time (flag_up_ramp False): per group, |cube - medfilt_time(5)| / p2p scatter >= 10,
        # cube above its 10th percentile, reset-artifact pixels never flagged; a flagged group drops its incoming diff
        from scipy.ndimage import median_filter
        mx = 62 if DET == "nrs1" else 58
        i0 = m.meta.exposure.integration_start
        art = np.zeros((n, ny, nx), bool)
        for j, jj in enumerate(range(i0, min(m.meta.exposure.integration_end, mx))):
            art[j, max(mx - (jj + 2), 0):max(min(mx - jj, ny), 0), :] = True
        gflag = np.zeros((n, G, ny, nx), bool)
        for g in range(G):
            cg = D[:, g]
            filt = median_filter(cg, (5, 1, 1))
            filt[-2:], filt[:2] = filt[-3], filt[3]
            sc = np.median(np.abs(0.5 * (cg[0:-2] + cg[2:]) - cg[1:-1]), axis=0)
            sc = np.where(sc == 0, np.inf, sc)
            gflag[:, g] = (np.abs(cg - filt) / sc >= 10) & (cg > np.nanpercentile(cg, 10)) & np.logical_not(art)
        jump = gflag[:, 1:]
        log("time-domain flags", int(gflag.sum()), " artifact pixels this segment", int(art.sum()))
'''
assert old in s
s = s.replace(old, new)
s = s.replace("  save=1              also save", "  jump=ramp|none|time up-the-ramp 10-sigma (default) | none | exoTEDRF time-domain flagging\n  save=1              also save")
open(p, "w").write(s)
print("patched")
