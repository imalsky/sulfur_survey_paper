"""Stage 1 of the rscd4 variant: reduce.py's Stage 1 with jwst's RSCD step given rscd_4groups.fits (override_rscd).
Eureka! 1.4 has no control-file key for an RSCD reference file, so the pipeline's run_eurekaS1 is wrapped.

usage: python s1_rscd_override.py VARIANT_CODE_DIR TARGET DETECTOR
"""

import sys
from pathlib import Path


def main() -> None:
    code = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(code))
    import reduce  # noqa: E402
    from eureka.S1_detector_processing import s1_process  # noqa: E402

    RSCD = code / "rscd_4groups.fits"
    assert RSCD.is_file(), RSCD
    shipped = s1_process.EurekaS1Pipeline.run_eurekaS1

    def run_eurekaS1(self, filename, meta, log):
        self.rscd.override_rscd = str(RSCD)
        for s in (self.jump, self.ramp_fit):
            s.override_gain = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/gain31.fits'
        log.writelog('  RSCD and gain 3.1 references overridden')
        return shipped(self, filename, meta, log)

    s1_process.EurekaS1Pipeline.run_eurekaS1 = run_eurekaS1
    print("PRODUCTS", reduce.PRODUCTS, flush=True)
    assert str(reduce.PRODUCTS).startswith(
        "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/box/"
    )
    reduce.run_stage(sys.argv[2], sys.argv[3], 1)


if __name__ == "__main__":  # the jump step spawns workers that import this file
    main()
