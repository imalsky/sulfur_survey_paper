"""Does a white-light fit repeat with the same seed? WASP-15b NRS1, from the kept Stage 4 files.

usage: taskset -c CPUS <Eureka! python> -E -s same_seed.py OUT_DIR     (three processes, about 4 minutes)
Fits the production control file twice as it is and once with the first limb-darkening coefficient larger by one part in
1e9, then compares the samples with the production ones. The earlier full run of the visit is compared too.
"""

import glob, os, re, shutil, subprocess, sys

import h5py, numpy as np

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
W = P + "data/inhouse_reductions/WASP-15b/"
OUT = sys.argv[1].rstrip("/") + "/"
S4 = "nrs1/Stage4_sci/"


def samples(topdir, det="nrs1"):
    """White-light samples of one run, by parameter."""
    with h5py.File(glob.glob(topdir + det + "/Stage5_white/*/*/S5_emcee_samples_white.h5")[0]) as h:
        return {k: h[k][()] for k in h if k != "sample"}


def same(a, b):
    """Whether two sets of arrays agree in every bit."""
    return all(np.array_equal(a[k], b[k], equal_nan=True) for k in a)


jobs = []
for arm in ("same1", "same2", "nudged"):
    top = OUT + arm + "/"
    shutil.copytree(W + S4, top + S4)
    shutil.copytree(W + "ecf/nrs1/s5_white", top + "ecf")
    ecf = top + "ecf/S5_wasp15b_nrs1.ecf"
    text = re.sub(r"(?m)^topdir .*$", "topdir " + top, open(ecf).read())
    open(ecf, "w").write(text)
    if arm == "nudged":
        with h5py.File(glob.glob(top + S4 + "*/*/*LCData.h5")[0], "r+") as h:
            h["exotic-ld_quad_white"][:, 0] *= 1 + 1e-9
    cmd = [sys.executable, "-I", "-B", P + "code/reduction_pipeline/reduce.py", "s5chunk", top + "ecf"]
    env = dict(os.environ, MPLBACKEND="Agg", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    log = open(OUT + arm + ".log", "w")
    jobs.append(subprocess.Popen(cmd + ["wasp15b_nrs1", "1234"], stdout=log, stderr=log, env=env))
if any([j.wait() for j in jobs]):
    raise SystemExit("a fit failed: see the logs in " + OUT)

first = samples(W)
for arm in ("same1", "same2", "nudged"):
    s = samples(OUT + arm + "/")
    move = {k: float(f"{np.median(s[k]) - np.median(first[k]):.2g}") for k in s}
    print(f"{arm:7s} every sample equal to production: {same(s, first)}; medians move by {move}")
print("errors of production:", {k: float(f"{np.std(v):.2g}") for k, v in first.items()})
old = sorted(glob.glob(W + "superseded_*/"))[-1]
for det in ("nrs1", "nrs2"):
    with (
        h5py.File(glob.glob(f"{W}{det}/Stage4_sci/*/*/*LCData.h5")[0]) as a,
        h5py.File(glob.glob(f"{old}{det}/Stage4_sci/*/*/*LCData.h5")[0]) as b,
    ):
        light = same({k: a[k][()] for k in a}, {k: b[k][()] for k in b})
    white = same(samples(W, det), samples(old, det))
    print(f"earlier full run, {det}: every Stage 4 array equal: {light}; every white-light sample equal: {white}")
