"""Write one Stage 5 variant of the HAT-P-12b MIRI 'pub' channel fits, from the production control files.

Adapted from records/reduction_checks/miri_pass_bar_traces/make_variant_h12.py (same repointing; new changes).

usage: python -I make_variant.py NAME CHANGE[,CHANGE...] [NSTEPS NBURN] [--stage4 DIR --bins FILE --ecfsrc DIR]

CHANGE is one of:
  control    none (the production files, repointed)
  lsq        fit_method [lsq] (maximum likelihood only, same model)
  noramp     no exponential ramp (expramp, r0, r1 removed)
  trimN      the first N integrations removed (production removes 6)
  quad       a quadratic term in time added to the polynomial baseline (c2 free, N(0, 0.01))
  pos        ypos and ywidth decorrelation, N(0, 0.1) each
  orbit_teatro  a/R* 11.93 and inclination 89.62 (Crouzet et al. 2025 Table A.1, TEATRO NIRSpec white fit)
  orbit_cascade a/R* 11.72 and inclination 88.9 (Crouzet et al. 2025 Table A.1, CASCADe NIRSpec)
  ld=FILE    u1, u2 fixed per channel from FILE (columns u1 u2, one row per channel), generated LD off
  r1wide     r1 uniform 1-150 per day (the public timing-control file, S5_fit_par_hat-p-12b.epf)
"""

import re
import shutil
import sys
from pathlib import Path

import numpy as np

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
PROD = PAPER / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS"
HERE = PAPER / "scratch/h12_miri_why/runs"
LABEL = "hatp12b_miri_lrs_mirimage"


def sub(text: str, pattern: str, repl: str) -> str:
    new, n = re.subn(pattern, repl, text, flags=re.M)
    if n != 1:
        raise ValueError(f"pattern {pattern!r} matched {n} times")
    return new


def main() -> None:
    args = sys.argv[1:]
    opts = {}
    for k in ("--stage4", "--bins", "--ecfsrc"):
        if k in args:
            i = args.index(k)
            opts[k] = Path(args[i + 1])
            del args[i : i + 2]
    name, changes = args[0], args[1].split(",")
    nsteps, nburn = (int(args[2]), int(args[3])) if len(args) > 3 else (9000, 2000)
    stage4 = opts.get("--stage4", PROD / "mirimage/Stage4_pub")
    bins = opts.get("--bins", PROD / "mirimage/bins_pub.txt")
    ecfsrc = opts.get("--ecfsrc", PROD / "ecf/mirimage/s5_pub")
    nch = len(np.atleast_2d(np.loadtxt(bins)))
    top = HERE / name
    if top.exists():
        raise FileExistsError(top)
    (top / "mirimage").mkdir(parents=True)
    shutil.copy2(PROD / "orbit.json", top / "orbit.json")
    shutil.copy2(bins, top / "mirimage/bins_pub.txt")
    (top / "mirimage/Stage4_pub").symlink_to(stage4)
    for ch in range(nch):
        src = ecfsrc / f"chunk{ch:02d}"
        dst = top / f"ecf/chunk{ch:02d}"
        dst.mkdir(parents=True)
        ecf = (src / f"S5_{LABEL}.ecf").read_text()
        epf = (src / "S5_fit_par.epf").read_text()
        ecf = sub(ecf, r"^topdir\s+.*$", f"topdir              {top}/")
        ecf = sub(ecf, r"^run_nsteps\s+\d+", f"run_nsteps          {nsteps}")
        ecf = sub(ecf, r"^run_nburn\s+\d+", f"run_nburn           {nburn}")
        ecf = sub(ecf, r"^skip_channels\s+\[.*\]", f"skip_channels {[c for c in range(nch) if c != ch]}")
        s4dir = re.search(r"^inputdir\s+(\S+)", ecf, flags=re.M).group(1)
        if not (top / s4dir).exists():
            found = sorted((top / "mirimage/Stage4_pub").glob("S4_*"))
            ecf = sub(ecf, r"^inputdir\s+\S+", f"inputdir            mirimage/Stage4_pub/{found[-1].name}/")
        funcs = ["batman_tr", "polynomial", "expramp"]
        clips = eval(re.search(r"^manual_clip\s+(\[.*\])", ecf, flags=re.M).group(1))  # noqa: S307 (our file)
        if clips[0] != [0, 6]:
            raise ValueError(clips)
        for c in changes:
            if c == "control":
                pass
            elif c == "lsq":
                ecf = sub(ecf, r"^fit_method\s+\[emcee\]", "fit_method          [lsq]")
            elif c == "noramp":
                funcs.remove("expramp")
                epf = sub(epf, r"^r0 .*\n", "")
                epf = sub(epf, r"^r1 .*\n", "")
            elif re.fullmatch(r"trim\d+", c):
                clips[0] = [0, int(c[4:])]
            elif c == "quad":
                epf = sub(
                    epf, r"^(c1 .*\n)", r"\g<1>c2          0               'free'          0           0.01        N\n"
                )
            elif c == "pos":
                funcs += ["ypos", "ywidth"]
                epf += "\nypos         0.0     'free'   0.0   0.1   N\nywidth       0.0     'free'   0.0   0.1   N\n"
            elif c in ("orbit_teatro", "orbit_cascade"):
                a, inc = (11.93, 89.62) if c == "orbit_teatro" else (11.72, 88.9)
                epf = sub(epf, r"^inc .*$", f"inc          {inc}     'fixed'    0      90      U")
                epf = sub(epf, r"^a .*$", f"a            {a}      'fixed'    1        100        U")
            elif c.startswith("ld="):
                u = np.loadtxt(c[3:])
                ecf = sub(ecf, r"^use_generate_ld\s+\S+", "use_generate_ld     None")
                epf = sub(
                    epf, r"^u1 .*$", f"u1          {u[ch, 0]:.6f}        'fixed'         0           1           U"
                )
                epf = sub(
                    epf, r"^u2 .*$", f"u2          {u[ch, 1]:.6f}        'fixed'         0           1           U"
                )
            elif c == "r1wide":
                epf = sub(epf, r"^(r1\s+\S+\s+'free'\s+)5\.0(\s+)100\.0", r"\g<1>1.0\g<2>150.0")
            else:
                raise ValueError(c)
        ecf = sub(ecf, r"^manual_clip\s+\[.*\]", f"manual_clip     {clips}")
        ecf = sub(ecf, r"^run_myfuncs\s+\[[^\]]*\]", f"run_myfuncs         [{','.join(funcs)}]")
        (dst / f"S5_{LABEL}.ecf").write_text(ecf)
        (dst / "S5_fit_par.epf").write_text(epf)
    print(top)


if __name__ == "__main__":
    main()
