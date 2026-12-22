"""Stage 1 cache (stage1_cache.py) with the jwst reference-pixel step replaced by hxrg-ref-pixel on the group cube.

Beatty et al. 2024 re-ran "the reference pixel correction using hxrg-ref-pixel" (beatty.txt:1105-1110). This arm
applies the package (github.com/JarronL/hxrg_ref_pixels, HEAD 86152b2, cloned to dl_hxrg/repo and read) to each
integration's group cube (ngroups, 256, 2048) in place of jwst's RefPixStep, at the step's place in Detector1:
  hxrgB: reffix_hxrg(cube, nchans=4, top_ref=False, bot_ref=True, nbot=4, altcol=True, fixcol=False): the
         subarray's only reference rows are the bottom four (checked from the pixel DQ below).
  hxrgC: hxrgB plus the package's side-column (1/f) correction, fixcol=True (ref_filter with its defaults, left
         and right four reference columns).
  hxrgT: the package defaults (top_ref=True, ntop=4): rows 252-255 are science rows, used as "top references".
Everything else is the production Stage 1 (stage1_cache.py), then the same cache.
usage: stage1_hxrg.py TAG SEG     (TAG hxrgB, hxrgC or hxrgT)
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/dl_hxrg/repo")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts")
from ref_pixels import reffix_hxrg  # noqa: E402

import stage1_cache  # noqa: E402

KW = {
    "hxrgB": dict(nchans=4, top_ref=False, bot_ref=True, nbot=4, altcol=True, fixcol=False),
    "hxrgC": dict(nchans=4, top_ref=False, bot_ref=True, nbot=4, altcol=True, fixcol=True),
    "hxrgT": dict(nchans=4, top_ref=True, bot_ref=True, ntop=4, nbot=4, altcol=True, fixcol=False),
}


def patch(tag):
    from jwst import datamodels
    from jwst.refpix import RefPixStep

    kw = KW[tag]

    def process(self, step_input):
        with datamodels.open(step_input) as m:
            out = m.copy()
        ref = (out.pixeldq & (1 << 31)) > 0
        rows = np.flatnonzero(ref.all(axis=1))
        assert list(rows) == [0, 1, 2, 3], f"reference rows {rows}"
        d = out.data
        for i in range(d.shape[0]):
            cube = np.array(d[i], dtype=np.float64)
            cube = reffix_hxrg(cube, in_place=True, **kw)
            d[i] = cube.astype(d.dtype)
        out.data = d
        out.meta.cal_step.refpix = "COMPLETE"
        print(f"hxrg {tag}: {d.shape[0]} integrations, kwargs {kw}", flush=True)
        return out

    RefPixStep.process = process


if __name__ == "__main__":
    patch(sys.argv[1])
    stage1_cache.main()
