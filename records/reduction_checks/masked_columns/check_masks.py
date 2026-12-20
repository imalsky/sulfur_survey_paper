"""Read-only check of todo item 22: every visit with masked_wavelengths_um lacks exactly its masked columns.

For each target and detector with a mask in targets.toml (frozen copy of HEAD), on both grids:
  1. the bins file the driver writes now (reduce.write_bins, its np.savetxt captured, nothing written) equals the
     product's bins_<grid>.txt, and each nominal bin it drops has a printed reason (coverage, fit band, mask);
  2. science grid: the spectrum file's rows equal bins_sci.txt;
  3. the Stage 4 control file actually run (its copy in the Stage 4 output) masks exactly the Stage 3 static-flag
     columns plus the Stage 3 columns whose wavelength lies in the mask, and the saved Stage 4 SpecData has
     every one of those columns masked in every integration;
  4. every mask range either removed whole bins (absent from the bins file) or sits inside kept bins whose
     masked columns are flagged (3); compare.json's uncompared published bins are inside pass_bar_excluded_um.
usage: check_masks.py   (run from the frozen reduction_pipeline folder's parent with the Eureka! Python)
"""
import contextlib
import glob
import io
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

FROZEN = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/52c9295/code/reduction_pipeline")
sys.path.insert(0, str(FROZEN))
import reduce as r  # noqa: E402

TOL = 1.5e-6
captured: dict[str, np.ndarray] = {}


def fake_savetxt(path, arr, fmt=None):
    captured[str(path)] = np.asarray(arr)


def main() -> None:
    r.np.savetxt = fake_savetxt  # write_bins must not write into the products
    ok_all = True
    for target in r.load_targets():
        if target in ("defaults", "excluded"):
            continue
        for det in r.detectors(target):
            s = r.load_settings(target, det)
            if not s["masked_wavelengths_um"]:
                continue
            topdir = r.topdir_of(target)
            mask = np.asarray(s["masked_wavelengths_um"], float).reshape(-1, 2)
            stage3 = r.newest_dir(topdir, det, "Stage3", s["stage3_revision"])
            static = r.stage3_record(str(topdir / stage3))["masked_columns"]
            x, wave = r.stage3_columns(topdir, stage3, det)
            in_mask = r.in_published_mask(s, wave)
            want_cols = sorted(set(static) | set(x[in_mask].tolist()))
            print(f"\n== {target} {det}: mask {mask.tolist()}; Stage 3 {stage3}; {in_mask.sum()} masked-wavelength "
                  f"columns, {len(static)} static-flag columns")
            for grid in ("sci", "pub"):
                ok = True
                buf = io.StringIO()
                with contextlib.redirect_stdout(buf):
                    r.write_bins(s, topdir, grid, want_cols)
                new = captured.pop(str(topdir / det / f"bins_{grid}.txt"))
                prod = np.atleast_2d(np.loadtxt(topdir / det / f"bins_{grid}.txt"))
                same = new.shape == prod.shape and np.allclose(new, prod, atol=TOL, rtol=0)
                ok &= same
                nom_lo, nom_hi = r.bin_edges(s["sci_bins"] if grid == "sci" else s["pub_file"])
                kept = [np.any((np.abs(prod[:, 0] - a) < 1e-5) & (np.abs(prod[:, 1] - b) < 1e-5))
                        for a, b in zip(nom_lo, nom_hi)]
                dropped = [(a, b) for a, b, k in zip(nom_lo, nom_hi, kept) if not k]
                reasons = [ln for ln in buf.getvalue().splitlines() if "dropped bin" in ln]
                print(f"  {grid}: product bins {len(prod)}, recomputed {len(new)}, identical {same}; nominal "
                      f"{len(nom_lo)}, dropped {len(dropped)}, reasons printed {len(reasons)}")
                for ln in reasons:
                    print("    " + ln)
                if len(dropped) != len(reasons):
                    ok = False
                    print(f"    UNEXPLAINED: {len(dropped)} dropped vs {len(reasons)} reasons: {dropped}")
                # mask ranges against bins: whole-bin removals and partial overlaps
                for lo, hi in mask:
                    whole = [(a, b) for a, b in dropped if a >= lo - 1e-4 and b <= hi + 1e-4]
                    part = [(a, b) for a, b in prod if a < hi and b > lo]
                    cols = int(((wave >= lo) & (wave <= hi)).sum())
                    fr = [float(np.mean(in_mask[(wave >= a) & (wave < b)])) for a, b in part]
                    print(f"    mask {lo}-{hi}: {cols} columns; kept bins overlapping {len(part)} (fraction of their "
                          f"columns masked {[round(v, 2) for v in fr]}); dropped bins inside {len(whole)}")
                if grid == "sci":
                    sp = pd.read_csv(glob.glob(str(topdir / "spectrum" / f"*_{det.upper()}_R100.csv"))[0])
                    rows_ok = len(sp) == len(prod) and np.allclose(sp[["wave_low", "wave_hig"]].to_numpy(), prod,
                                                                   atol=TOL, rtol=0)
                    print(f"  spectrum rows {len(sp)} equal bins_sci.txt: {rows_ok}")
                    ok &= rows_ok
                else:
                    cj = json.loads((topdir / "compare.json").read_text())
                    nc = cj["groups"][det]["published_bins_not_compared_um"]
                    excl = np.asarray(s["pass_bar_excluded_um"], float).reshape(-1, 2)
                    meets = [bool(((a < mask[:, 1]) & (b > mask[:, 0])).any()) for a, b in nc]
                    inside = [any(a >= e0 - 1e-5 and b <= e1 + 1e-5 for e0, e1 in excl) for a, b in nc]
                    print(f"  compare.json published bins not compared: {nc}; meet the mask: {meets}; inside "
                          f"pass_bar_excluded_um: {inside}")
                    ok &= all(i for m, i in zip(meets, inside) if m)
                # Stage 4 control file as run, and the saved mask
                s4 = glob.glob(str(topdir / det / f"Stage4_{grid}" / "S4_*" / "*" / "S4_*.ecf"))
                assert len(s4) == 1, s4
                ecf = Path(s4[0]).read_text()
                run_cols = eval(re.search(r"(?m)^mask_columns\s+(\[[^\]]*\])", ecf).group(1))
                cols_ok = sorted(run_cols) == want_cols
                spec = glob.glob(str(Path(s4[0]).parent / "S4_*_SpecData.h5"))[0]
                with h5py.File(spec, "r") as f:
                    sx, om = np.asarray(f["x"][:]), np.asarray(f["optmask"][:]).astype(bool)
                mcols = x[in_mask]
                idx = np.flatnonzero(np.isin(sx, mcols))
                all_masked = idx.size == mcols.size and bool(om[:, idx].all())
                log = Path(s4[0]).with_suffix(".log").read_text()
                not_found = len(re.findall("not found in optmask", log))
                print(f"  Stage 4 {grid}: mask_columns as run {len(run_cols)} == static + mask-wavelength "
                      f"{len(want_cols)}: {cols_ok}; masked-wavelength columns all masked in every integration of "
                      f"the S4 SpecData: {all_masked}; 'not found' warnings {not_found}")
                ok &= cols_ok and all_masked and not_found == 0
                print(f"  {grid}: {'OK' if ok else 'PROBLEM'}")
                ok_all &= ok
    print("\nALL OK" if ok_all else "\nPROBLEMS FOUND")


if __name__ == "__main__":
    main()
