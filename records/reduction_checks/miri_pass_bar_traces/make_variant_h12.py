"""Write one Stage 5 variant of the HAT-P-12b MIRI 'pub' channel fits, from the production control files.

usage: python -I make_variant_h12.py NAME CHANGE[,CHANGE...] [NSTEPS NBURN]

CHANGE is one of:
  control   none (the production files, repointed)
  noramp    no exponential ramp in the channel fits (expramp, r0, r1 removed)
  r1white   r1 fixed at the white-light median (the channels' start value)
  trim50    the first 50 integrations removed (the public HAT-P-12b MIRI timing control, arXiv:2610.19328)
  freeld    u1, u2 free, U(-1, 2), started at our ExoTiC-LD values (their EPF, LRS_ECFs/S5_..._white_fitpar.epf:28-29)
  theirld   u1, u2 fixed at their table (LRS_PolyShiftedOnlyq1_MPS2_Kipping2013_dl025.txt rows 0-19, read as
            Kipping q1, q2 and converted to quadratic u1, u2)
  r1_500    r1 uniform 5-500 per day (their EPF:57)
  trim800   the first 800 integrations removed (their S5 ecf manual_clip [[None,800]])
  centroid  ypos and ywidth decorrelation, N(0, 0.1) each (their EPF:59-60, ecf run_myfuncs)
  gp        Matern-3/2 celerite GP on time, A U(-22,-8), m U(-8,0) (their EPF:62-63, ecf GP lines)
  orbit     their fixed orbit: P 3.06785192079346, t0 56486.92500202 BMJD_TDB, inc 88.985, a/R* 12.65 (their EPF:12-16)
  priors    their scatter_mult U(0.8, 10), r0 N(0, 0.05), rp N(0.171, 0.005) (their EPF)
  spots     fleck_tr with their three spots fixed (their EPF:39-49), spotcon free N(0.765, 0.2), spotnpts 300,
            and our two spot-window clips dropped (the start trim stays)
"""
import re
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
PROD = PAPER / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS"
HERE = PAPER / "scratch/par/w80_miri/runs_h12"
LABEL = "hatp12b_miri_lrs_mirimage"
REC = PAPER / ("data/published_spectra/raw/zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/"
               "final_EurekaResults/LRS_ECFs")
THEIR_P, THEIR_T0 = 3.06785192079346, 56486.92500202
TIME_OFFSET = 59846.0
SPOTS = """
# Their three spots (Zenodo 25105532 LRS_ECFs/S5_wasp80b_transit_white_fitpar.epf:36-49)
spotnpts	300					'fixed'
spotcon		0.7657588507122237	'free'			0.765			0.2			N
spotrad		0.03215964987242742	'fixed'			0				0.1			U
spotlat		-21.23788017253613	'fixed'			-21				10			N
spotlon		-25.38264569388808	'fixed'			-25				10			N
spotrad1	0.05661312242437391	'fixed'			0				0.1			U
spotlat1	-3.6279208297437657	'fixed'			-3				10			N
spotlon1	21.831783975178197	'fixed'			23				10			N
spotrad2	0.04694262811415624	'fixed'			0				0.1			U
spotlat2	-13.470782054260514	'fixed'			-14				10			N
spotlon2	43.488320462179345	'fixed'			43				10			N
"""


def sub(text: str, pattern: str, repl: str) -> str:
    new, n = re.subn(pattern, repl, text, flags=re.M)
    if n != 1:
        raise ValueError(f"pattern {pattern!r} matched {n} times")
    return new


def main() -> None:
    name, changes = sys.argv[1], sys.argv[2].split(",")
    nsteps, nburn = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (9000, 2000)
    top = HERE / name
    if top.exists():
        raise FileExistsError(top)
    (top / "mirimage").mkdir(parents=True)
    shutil.copy2(PROD / "orbit.json", top / "orbit.json")
    shutil.copy2(PROD / "mirimage/bins_pub.txt", top / "mirimage/bins_pub.txt")
    (top / "mirimage/Stage4_pub").symlink_to(PROD / "mirimage/Stage4_pub")
    t_q = np.loadtxt(REC / "LRS_PolyShiftedOnlyq1_MPS2_Kipping2013_dl025.txt")
    for ch in range(25):
        src = PROD / f"ecf/mirimage/s5_pub/chunk{ch:02d}"
        dst = top / f"ecf/chunk{ch:02d}"
        dst.mkdir(parents=True)
        ecf = (src / f"S5_{LABEL}.ecf").read_text()
        epf = (src / "S5_fit_par.epf").read_text()
        ecf = sub(ecf, r"^topdir\s+.*$", f"topdir              {top}/")
        ecf = sub(ecf, r"^run_nsteps\s+\d+", f"run_nsteps          {nsteps}")
        ecf = sub(ecf, r"^run_nburn\s+\d+", f"run_nburn           {nburn}")
        funcs = ["batman_tr", "polynomial", "expramp"]
        clip = re.search(r"^manual_clip\s+(\[.*\])", ecf, flags=re.M).group(1)
        clips = eval(clip)  # noqa: S307 (our own saved control file)
        for c in changes:
            if c == "control":
                pass
            elif c == "noramp":
                funcs.remove("expramp")
                epf = sub(epf, r"^r0 .*\n", "")
                epf = sub(epf, r"^r1 .*\n", "")
            elif c == "r1white":
                epf = sub(epf, r"^(r1\s+\S+\s+)'free'", r"\g<1>'fixed'")
            elif c == "trim50":
                if clips[0] != [0, 6]:
                    raise ValueError(clips)
                clips[0] = [0, 50]
            elif c == "freeld":
                epf = sub(epf, r"^u1 .*$", "u1          0.2             'free'          -1          2           U")
                epf = sub(epf, r"^u2 .*$", "u2          0.2             'free'          -1          2           U")
            elif c == "theirld":
                q1, q2 = t_q[ch]
                u1, u2 = 2 * np.sqrt(q1) * q2, np.sqrt(q1) * (1 - 2 * q2)
                ecf = sub(ecf, r"^use_generate_ld\s+\S+", "use_generate_ld     None")
                epf = sub(epf, r"^u1 .*$", f"u1          {u1:.6f}        'fixed'         0           1           U")
                epf = sub(epf, r"^u2 .*$", f"u2          {u2:.6f}        'fixed'         0           1           U")
            elif c == "r1_500":
                epf = sub(epf, r"^(r1\s+\S+\s+'free'\s+5\.0\s+)100\.0", r"\g<1>500.0")
            elif c == "trim800":
                if clips[0] != [0, 31]:
                    raise ValueError(clips)
                clips[0] = [0, 800]
            elif c == "centroid":
                funcs += ["ypos", "ywidth"]
                epf += ("\nypos         0.0     'free'   0.0   0.1   N\n"
                        "ywidth       0.0     'free'   0.0   0.1   N\n")
            elif c == "gp":
                funcs += ["GP"]
                epf += ("\nA            -15     'free'   -22   -8   U\n"
                        "m            -1      'free'   -8    0    U\n")
            elif c == "orbit":
                n = round((TIME_OFFSET + 0.2228 - THEIR_T0) / THEIR_P)
                t0 = THEIR_T0 + n * THEIR_P - TIME_OFFSET
                epf = sub(epf, r"^per .*$", f"per          {THEIR_P}   'fixed'   {THEIR_P}   1e-5   N")
                epf = sub(epf, r"^t0 .*$", f"t0           {t0:.8f}   'fixed'    0       10       U")
                epf = sub(epf, r"^inc .*$", "inc          88.985     'fixed'    0      90      U")
                epf = sub(epf, r"^a .*$", "a            12.65      'fixed'    1        100        U")
            elif c == "priors":
                epf = sub(epf, r"^scatter_mult .*$", "scatter_mult 1.39   'free'   0.8   10   U")
                epf = sub(epf, r"^r0 .*$", "r0           0.0001   'free'   0.0   0.05   N")
                epf = sub(epf, r"^rp (\s+\S+\s+'free'\s+)\S+\s+\S+(\s+N)", r"rp \g<1>0.171 0.005\g<2>")
            elif c == "spots":
                funcs[0] = "fleck_tr"
                clips = [cl for cl in clips if cl not in ([2232, 2327], [2690, 3194])]
                epf += SPOTS
            else:
                raise ValueError(c)
        ecf = sub(ecf, r"^manual_clip\s+\[.*\]", f"manual_clip     {clips}")
        ecf = sub(ecf, r"^run_myfuncs\s+\[[^\]]*\]", f"run_myfuncs         [{','.join(funcs)}]")
        (dst / f"S5_{LABEL}.ecf").write_text(ecf)
        (dst / "S5_fit_par.epf").write_text(epf)
    print(top)


if __name__ == "__main__":
    main()
