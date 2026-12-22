"""HD 189733b F322W2: our Stage 1 with SPARTA's reference files (sparta_src/constants.py, NIRCam SUBGRISM64):
superbias 0145, dark 0364, readnoise 0180, gain 0097, mask 0063, linearity 0052, instead of the CRDS context
jwst_1535 selections. Extracted exactly as process_bg322.py's eu arm (box half-width 9, our background), so the paired
change against out/<seg>.npz "eu" is the reference files' effect alone.

usage: process_ref322.py SEGFILE OUTDIR
Writes OUTDIR/ref_<seg>.npz with time, eu (copied from out/<seg>.npz) and eu_refs.
"""
import os
import shutil
import sys
import time as _t

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
import process_bg322 as pb  # noqa: E402

R = "/scratch/imalsky/crds_cache/references/jwst/nircam/"
O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"


def run_s1_refs(segfile, work):
    from eureka.S1_detector_processing import s1_process

    ind = os.path.join(work, "in")
    os.makedirs(ind, exist_ok=True)
    link = os.path.join(ind, os.path.basename(segfile))
    if not os.path.exists(link):
        os.symlink(segfile, link)
    ecfdir = os.path.join(work, "ecf") + "/"
    os.makedirs(ecfdir, exist_ok=True)
    out = []
    for ln in open(pb.ECF).read().splitlines():
        k = ln.split()[0] if ln.strip() and not ln.startswith("#") else None
        if k == "topdir":
            ln = f"topdir {work}/"
        elif k == "inputdir":
            ln = "inputdir in/"
        elif k == "outputdir":
            ln = "outputdir S1/"
        elif k == "maximum_cores":
            ln = "maximum_cores 'none'"
        elif k == "isplots_S1":
            ln = "isplots_S1 0"
        out.append(ln)
    out.append("save_results False")
    open(ecfdir + "S1_seg.ecf", "w").write("\n".join(out) + "\n")
    cap = {}
    orig_run = s1_process.EurekaS1Pipeline.run

    def capture_run(self, filename):
        self.save_results = False
        self.superbias.override_superbias = R + "jwst_nircam_superbias_0145.fits"
        self.dark_current.override_dark = R + "jwst_nircam_dark_0364.fits"
        self.linearity.override_linearity = R + "jwst_nircam_linearity_0052.fits"
        self.dq_init.override_mask = R + "jwst_nircam_mask_0063.fits"
        for st in (self.jump, self.ramp_fit):
            st.override_readnoise = R + "jwst_nircam_readnoise_0180.fits"
            st.override_gain = R + "jwst_nircam_gain_0097.fits"
        rr = self.ramp_fit.run

        def rf_cap(x):
            o = rr(x)
            cap["A"] = (np.array(o[1].data, dtype=np.float64), np.array(o[1].dq))
            cap["refs"] = {k: os.path.basename(str(getattr(x.meta.ref_file, k).name))
                           for k in ("superbias", "dark", "linearity", "mask", "readnoise", "gain")
                           if getattr(x.meta.ref_file, k, None) is not None}
            return o

        self.ramp_fit.run = rf_cap
        return orig_run(self, filename)

    s1_process.EurekaS1Pipeline.run = capture_run
    try:
        s1_process.rampfitJWST("seg", ecf_path=ecfdir)
    finally:
        s1_process.EurekaS1Pipeline.run = orig_run
    return cap


def main():
    segfile, outdir = sys.argv[1], sys.argv[2]
    seg = os.path.basename(segfile).split("-")[1].split("_")[0]
    work = os.path.join(outdir, "work_ref_" + seg)
    os.makedirs(work, exist_ok=True)
    t0 = _t.time()
    cap = run_s1_refs(segfile, work)
    print(seg, "reference files used:", cap.get("refs"), flush=True)
    A, dq = cap["A"]
    yc = np.load(f"{O}/out/trace.npy")
    static = np.mean((dq & 1) > 0, axis=0) > 0.5
    flag = ((dq & 1) > 0) | static[None]
    im0 = np.where(flag, np.nan, A)
    spec, _ = pb.box(pb.bg_eu(im0, yc), yc, flag)
    old = np.load(f"{O}/out/{seg}.npz")
    assert old["eu"].shape == spec.shape
    np.savez(os.path.join(outdir, f"ref_{seg}.npz"), time=old["time"], eu=old["eu"], eu_refs=spec)
    shutil.rmtree(work, ignore_errors=True)
    print(seg, f"DONE in {(_t.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
