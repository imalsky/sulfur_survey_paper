"""Item 6: can stcal 1.22.0's jump flags depend on the number of row slices?  Calls the slice worker (twopoint_difference.find_crs)
itself on synthetic ramps with JWST's default jump settings.  A group counts as 'flagged' in groups_all_set_dnu only if EVERY pixel
of the slice has DO_NOT_USE in it, so one slice with fully flagged groups can switch to another detection branch than its neighbours.
Cases: (A) whole array vs two halves, no fully flagged group anywhere (the real-data situation);
(B) the same data with two groups fully DO_NOT_USE in the rows of the second half only, nints < 100 (single-pass branch needs
ngroups-1-flagged >= min_diffs_single_pass = 10); (C) as B with nints*ngroups just over 100 and only_use_ints False (sigma-clip gate)."""
import numpy as np
from stcal.jump import twopoint_difference as twopt
from stcal.jump.twopoint_difference_class import TwoPointParams
SAT, JUMP, DNU = 2, 4, 1
def params(ngroups, only_use_ints=True):
    p = TwoPointParams()
    p.normal_rej_thresh = 4.0; p.two_diff_rej_thresh = 6.0; p.three_diff_rej_thresh = 5.0; p.nframes = (1,)
    p.flag_4_neighbors = False; p.max_jump_to_flag_neighbors = 200.0; p.min_jump_to_flag_neighbors = 10.0
    p.fl_good = 0; p.fl_sat = SAT; p.fl_jump = JUMP; p.fl_ngv = 0; p.fl_dnu = DNU; p.fl_ref = 0
    p.after_jump_flag_e1 = 0.0; p.after_jump_flag_n1 = 0; p.after_jump_flag_e2 = 0.0; p.after_jump_flag_n2 = 0
    p.minimum_groups = 3; p.minimum_sigclip_groups = 100; p.only_use_ints = only_use_ints; p.min_diffs_single_pass = 10
    p.dt_group = np.ones(ngroups - 1); p.n_reads_groupdiff = np.ones(ngroups - 1)
    return p
def cube(nints, ngroups, nrows, ncols, seed, crrate=0.005):
    rng = np.random.default_rng(seed)
    rate = rng.uniform(50, 400, (nrows, ncols))
    d = np.cumsum(rng.poisson(rate, (nints, ngroups, nrows, ncols)).astype(np.float64), axis=1)
    # cosmic rays: ~0.5 % of pixel-integrations get a step of 30-300 counts at a random group
    hit = rng.random((nints, nrows, ncols)) < crrate
    ints, rows, cols = np.nonzero(hit)
    for i, r, c in zip(ints, rows, cols):
        g = rng.integers(2, ngroups - 1); d[i, g:, r, c] += rng.uniform(30, 300)
    return d
def flags(d, g, rn2, p):
    out = twopt.find_crs(d.copy(), g.copy(), rn2, p)
    return out[0]
def compare(label, nints, ngroups, only_use_ints, dnu_groups, seed=1, crrate=0.005):
    nrows, ncols = 64, 64
    d = cube(nints, ngroups, nrows, ncols, seed, crrate)
    g = np.zeros(d.shape, dtype=np.uint8)
    h = nrows // 2
    for k in dnu_groups: g[0, k, h:, :] |= DNU            # a group fully DO_NOT_USE in the rows of the second half, integration 0
    rn2 = np.full((nrows, ncols), 25.0)
    p = params(ngroups, only_use_ints)
    whole = flags(d, g, rn2, p)
    halves = np.concatenate([flags(d[:, :, :h], g[:, :, :h], rn2[:h], p), flags(d[:, :, h:], g[:, :, h:], rn2[h:], p)], axis=2)
    diff = (whole != halves)
    print(f'{label}: nints {nints} ngroups {ngroups} only_use_ints {only_use_ints}, fully flagged groups in half 2: {len(dnu_groups)}; '
          f'jump flags whole {int(np.count_nonzero(whole & JUMP))}, two slices {int(np.count_nonzero(halves & JUMP))}; '
          f'group-samples that differ: {int(diff.sum())}')
compare('A  no flagged group      ', 20, 12, True, [])
compare('A2 no flagged group      ', 20, 14, True, [])
compare('B  2 flagged groups      ', 20, 12, True, [4, 7])
compare('B2 1 flagged group       ', 20, 12, True, [4])
compare('C  sigclip gate          ', 9, 12, False, [4, 7])   # 108 groups -> 106 usable in half 2? flagged groups: 2 -> 106 >= 100, still sigma clip
compare('C2 sigclip gate (7 flagged)', 9, 12, False, [1, 2, 3, 4, 5, 6, 7])  # 108 - 7 = 101 -> still above; shows the limit
compare('C3 sigclip gate (9 flagged)', 9, 12, False, [1, 2, 3, 4, 5, 6, 7, 8, 9])  # 108 - 9 = 99 < 100 -> half 2 leaves sigma clipping
# default settings (only_use_ints True), higher cosmic-ray rates so that ramps with two or more jumps occur
for rate in (0.05, 0.2):
    compare(f'B3 rate {rate}, 3 flagged', 20, 12, True, [3, 5, 8], seed=2, crrate=rate)
    compare(f'B4 rate {rate}, 0 flagged', 20, 12, True, [], seed=2, crrate=rate)
