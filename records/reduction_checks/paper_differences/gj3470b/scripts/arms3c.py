"""Sensitivity of the photutils reading of the Pegasus background (arms3b.bg_photutils) on one cached segment:
  PU_norow  photutils background alone (no row step), no flat
  PU0_flat  PU0 with the flat field
  PU0_f1    PU0 without the 3x3 mesh median filter
  PU0_o3    PU0 with photutils' default zoom order 3
  ctrl      pairing control
usage: arms3c.py TAG SEG"""
import sys
import warnings

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts")
import arms3 as A  # noqa: E402
import arms3b as B  # noqa: E402

warnings.filterwarnings("ignore")
NROW = A.NROW


def main():
    tag, seg = sys.argv[1], int(sys.argv[2])
    z = np.load(A.ITEM / "cache" / tag / f"seg{seg:03d}.npz")
    sci, err, errf, bad, refmask, flat = z["sci"], z["err"], z["errf"], z["bad"], z["refmask"], z["flat"]
    yr = np.round(np.load(A.TRACE)).astype(int)
    sci = np.where(np.concatenate([bad, np.zeros((len(bad), 256 - NROW, 2048), bool)], axis=1), np.nan, sci).astype(np.float64)
    sci[:, refmask] = 0.0
    with np.errstate(all="ignore"):
        scif = sci / np.where(refmask, 1.0, flat)[None]
    sub = sci[:, :NROW]
    med = np.nanmedian(sub, axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(sub - med[None]), axis=0)
    badA = bad | (np.abs(sub - med[None]) > 7 * np.maximum(mad, 1e-9)[None])
    del sub
    out = {"time": z["time"]}

    def save(name, f90, e, only="opt"):
        box, boxe, opt, opte = A.extract(f90, e, badA, yr, 9, "med")
        if only != "opt":
            out[f"{name}_box"], out[f"{name}_boxe"] = box, boxe
        out[f"{name}_opt"], out[f"{name}_opte"] = opt, opte

    fF = scif[:, :NROW]
    save("ctrl", fF - A.bg_A(fF, yr, 14), errf, only=None)
    save("PU_norow", sci[:, :NROW] - B.bg_photutils(sci, refmask), err)
    save("PU0_flat", A.row_sub(scif[:, :NROW] - B.bg_photutils(scif, refmask), 2044), errf)
    save("PU0_f1", A.row_sub(sci[:, :NROW] - B.bg_photutils(sci, refmask, filt=1), 2044), err)
    save("PU0_o3", A.row_sub(sci[:, :NROW] - B.bg_photutils(sci, refmask, order=3), 2044), err)
    dest = A.ITEM / "spectra" / f"{tag}_c"
    dest.mkdir(parents=True, exist_ok=True)
    tmp = dest / f"seg{seg:03d}.tmp.npz"
    np.savez_compressed(tmp, **out)
    tmp.rename(dest / f"seg{seg:03d}.npz")
    print(f"{tag} seg {seg}: arms {sorted(k for k in out if k.endswith(('_box', '_opt')))}", flush=True)


if __name__ == "__main__":
    main()
