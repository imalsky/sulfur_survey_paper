"""Print the requested keys of Eureka! control files exactly as written.

One line per stage file: key=value (value = text before '#', never cut), keys in file order,
duplicate keys kept. Requested exact keys that are absent are listed as 'absent: ...'.
Usage: extract_keys.py file [file ...]; the stage comes from the S<n> file-name prefix.
"""

import os
import re
import sys

# exact names to report by stage (reported as "absent" when missing)
EXACT = {
    "1": ["jump_rejection_threshold", "grouplevel_bg", "bias_correction", "remove_390hz"],
    "3": [
        "ywindow",
        "xwindow",
        "bg_hw",
        "spec_hw",
        "bg_deg",
        "bg_method",
        "p3thresh",
        "p7thresh",
        "median_thresh",
        "window_len",
        "fittype",
        "dqmask",
        "expand",
    ],
    "4": [
        "nspecchan",
        "wave_min",
        "wave_max",
        "clip_unbinned",
        "clip_binned",
        "sigma",
        "box_width",
        "maxiters",
        "mask_columns",
        "compute_ld",
    ],
    "5": ["fit_method", "run_myfuncs", "run_nsteps", "run_nwalkers", "run_nburn", "run_nlive", "manual_clip"],
}
# families and extras that are also printed when present
FAMILY = {
    "1": r"bg_.*|.*bias.*|skip_(firstframe|lastframe|rscd|emicorr)|.*(first|last)frame.*|p3thresh|"
    r"masktrace|expand_mask",
    "3": r"expand.*|p5thresh|bg_thresh|ff_outlier|orders|flag_bg|interp_method|bg_row_by_row",
    "4": r"sigma.*|box_width.*|maxiters.*|whitelc_mask|clip_white|mad_sigma.*|correctDrift",
    "5": r"lsq_first|run_sample|run_bound|run_tol|tune|draws|chains|target_accept|rescale_err|"
    r"use_generate_ld|ld_file.*|fit_par|GP_package|kernel_.*",
}
SUMMARISE = {"wave_low", "wave_hi"}  # long bin-edge lists: only their length is shown


def parse(path):
    """Yield (key, value) for each setting line of a control file; the value is the text before '#'."""
    for line in open(path, errors="replace"):
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        p = s.split(None, 1)
        yield p[0], (p[1].strip() if len(p) > 1 else "")


for path in sys.argv[1:]:
    base = os.path.basename(path)
    m = re.match(r"S(\d)", base)
    st = m.group(1) if m else "?"
    items, seen = [], set()
    for k, v in parse(path):
        seen.add(k)
        if k in SUMMARISE:
            items.append(f"{k}=<list of {v.count(',') + 1} values>")
        elif st in ("1", "2") and k.startswith("skip_"):
            if v.lower().startswith("true") or (st == "1" and re.fullmatch(FAMILY["1"], k)):
                items.append(f"{k}={v}")
        elif st in EXACT and (k in EXACT[st] or re.fullmatch(FAMILY[st], k, re.I)):
            items.append(f"{k}={v}")
    absent = [k for k in EXACT.get(st, []) if k not in seen]
    tail = f"; absent: {', '.join(absent)}" if absent else ""
    print(f"[{os.path.basename(os.path.dirname(path))}/{base}] " + "; ".join(items) + tail)
