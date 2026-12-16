"""Resolve, size and optionally fetch the CRDS reference files the replica needs for one uncal segment.

usage: python -E -s crds_check.py UNCAL [--fetch] [--limit-gb 8] [--context jwst_1290.pmap]

Run with the CRDS environment of run_replica.sh (context jwst_1293.pmap, forced by the record's run_DMS.py). The
types are those of the jwst steps exoTEDRF 2.0.0 calls with the record's yaml (Stage 1: DQInit, Saturation,
SuperBias, RefPix, Linearity, RampFit, GainScale; Stage 2: AssignWcs, SourceType, FlatField), the two exoTEDRF
fetches itself with get_reference_file ('spectrace' in the 1/f, tracing and Stage 3 steps, 'wavemap' in
box_extract_soss), and stpipe's pars-<step> for each Step.call. Prints each type's best reference, whether it is
cached and its size, and the total to fetch; --fetch downloads them only when that total is under --limit-gb.
--context resolves against another context (to compare with the paper's 1290); it cannot be used with --fetch.
"""

import argparse
import logging
import os
import sys
from pathlib import Path

import crds
from crds.client import api
from crds.core import config
from jwst import datamodels
from jwst.assign_wcs import AssignWcsStep
from jwst.dq_init import DQInitStep
from jwst.flatfield import FlatFieldStep
from jwst.gain_scale import GainScaleStep
from jwst.linearity import LinearityStep
from jwst.ramp_fitting import RampFitStep
from jwst.refpix import RefPixStep
from jwst.saturation import SaturationStep
from jwst.srctype import SourceTypeStep
from jwst.superbias import SuperBiasStep

CONTEXT = "jwst_1293.pmap"
STEPS = (DQInitStep, SaturationStep, SuperBiasStep, RefPixStep, LinearityStep, RampFitStep, GainScaleStep,
         AssignWcsStep, SourceTypeStep, FlatFieldStep)  # fmt: skip
EXTRA_TYPES = ("spectrace", "wavemap")
GB = 1e9

log = logging.getLogger("crds_check")


def reftypes() -> list[str]:
    """Return the reference types of the steps the replica calls, then their step-parameter types."""
    types = [t for s in STEPS for t in s.reference_file_types] + list(EXTRA_TYPES)
    types += [f"pars-{s.__name__.lower()}" for s in STEPS]
    return list(dict.fromkeys(types))


def main() -> None:
    """Resolve, size and optionally fetch the references; refuse above the size limit."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("uncal", type=Path)
    parser.add_argument("--fetch", action="store_true", help="download the missing references")
    parser.add_argument("--limit-gb", type=float, default=8.0)
    parser.add_argument("--context", default=CONTEXT, help="context to resolve against (listing only)")
    args = parser.parse_args()
    if args.fetch and args.context != CONTEXT:
        raise SystemExit(f"--fetch fetches only for {CONTEXT}, the record's context; drop --fetch")
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(message)s", force=True)  # jwst set handlers
    if os.environ.get("CRDS_CONTEXT") != CONTEXT or not os.environ.get("CRDS_PATH"):
        raise SystemExit(f"set CRDS_CONTEXT={CONTEXT} and CRDS_PATH as run_replica.sh does")
    with datamodels.open(str(args.uncal)) as m:
        header = m.get_crds_parameters()
    types = reftypes()
    best = crds.getrecommendations(header, reftypes=types, context=args.context, observatory="jwst")
    found = {t: f for t, f in best.items() if not str(f).startswith("NOT FOUND")}
    sizes = api.get_file_info_map("jwst", files=sorted(set(found.values())), fields=["size"])
    missing = 0
    log.info("context %s, cache %s", args.context, os.environ["CRDS_PATH"])
    for t in types:
        f = best.get(t, "not returned")
        if t not in found:
            log.info("%-24s %s", t, f)
            continue
        cached = Path(config.locate_file(f, "jwst")).exists()
        size = int(sizes[f]["size"])
        missing += 0 if cached else size
        log.info("%-24s %-44s %10.1f MB  %s", t, f, size / 1e6, "cached" if cached else "to fetch")
    log.info("to fetch: %.3f GB (limit %.1f GB)", missing / GB, args.limit_gb)
    if missing > args.limit_gb * GB:
        raise SystemExit(f"{missing / GB:.2f} GB to fetch is over the {args.limit_gb} GB limit: nothing fetched")
    if args.fetch:
        paths = crds.getreferences(header, reftypes=list(found), context=CONTEXT, observatory="jwst")
        for t, p in sorted(paths.items()):
            log.info("fetched %-24s %s %d bytes", t, p, Path(p).stat().st_size)
        log.info("CRDS_REFERENCES_RESOLVED %d types", len(paths))


if __name__ == "__main__":
    main()
