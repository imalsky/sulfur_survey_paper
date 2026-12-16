You are an independent expert on JWST time-series detector processing (the jwst pipeline's jump step, stcal, Eureka!). Read-only review. Check everything yourself; do not take my reading as given.

## Setting
A survey reduces 30 public JWST transit visits of 15 giant planets with Eureka! 1.4 on jwst 2.0.1 (CRDS jwst_1535.pmap): NIRSpec G395H/G395M/PRISM, NIRCam F322W2/F444W, NIRISS SOSS, MIRI LRS. Rule: one method for every visit, no per-visit special case, and each setting follows a published reduction unless a test shows the published value is defective.

## Finding to check
In stcal's `twopoint_difference.py` (installed copy: .eureka-env/lib/python3.12/site-packages/stcal/jump/twopoint_difference.py; the jwst 1.12.2 copy is at .eureka-env-jwst1122/lib/python3.11/site-packages/stcal/jump/twopoint_difference.py), when a file has at least `minimum_sigclip_groups` (default 100) integrations and `only_use_ints` is True, the step calls `astropy.stats.sigma_clip(first_diffs, sigma=rejection_threshold, axis=0)`: each pixel's group differences are clipped across the integrations of ONE exposure segment file, about the median, with the standard deviation of the same N values.

My claim: for one hit of size A on Gaussian noise s, the ratio is A / sqrt(s^2 + A^2 (N-1)/N^2), so a hit is flagged only when A/s > T / sqrt(1 - T^2 (N-1)/N^2), and never when T^2 (N-1) >= N^2. Numbers (script and log: sulfur_survey_paper/records/reduction_checks/baseline_w15/sigclip_limit.py and sigclip_limit.log): T=15: N=165 never, N=225 needs 225 s, N=230 needs 93 s, N=260 needs 40 s. T=10: 13 to 16 s. T=4: 4.1 s.

Evidence on WASP-15b G395H (program 3838; Kirk et al. 2025, arXiv:2410.08116; their Eureka! control files set jump_rejection_threshold 15 for NRS1 and 10 for NRS2 and leave minimum_sigclip_groups at its default):
- Their published Stage 1 rateints (jwst 1.12.2; files of 260, 260 and 165 integrations): JUMP_DET on 0.0030 of pixels in the first two files and 0.00000 in the third, on both detectors.
- Ours from the same raw data (jwst 2.0.1; today's archive files are 230, 230, 225 integrations): NRS1 (T=15) 0.0023, 0.0023, 0.0014; NRS2 (T=10) 0.0039 in all three.
- Ours with `minimum_sigclip_groups 100000` (so the classic two-point-difference test on each ramp): NRS1 0.0051 in the first file and 0.0051 in the third.
- Light curves: their baseline after the transit (the 165-integration file) is 148 ppm (NRS2) and 53 ppm (NRS1) too bright against ours, and their NRS2 depths are about 70 ppm deeper than ours with a slope. Over those integrations their images hold 1574 ppm more aperture flux than ours, 1565 ppm of it in the 0.39 % of pixels our jump step flags.
Group counts: this visit has few groups per integration (check the uncal headers if useful: sulfur_survey_paper/scratch/baseline_w15/rung1/uncal/).

## Questions
1. Is the analysis of the sigma-clipping mode right? Is there anything in the code path (iterations, masking, `only_use_ints`, multiprocessing slices, min groups) that changes it? Does the same hold in jwst 1.12.2?
2. Is this known? Any STScI issue, JDox note, Eureka! issue, or paper that reports it, or that recommends a setting for TSO data because of it?
3. What do published JWST transit reductions actually do for the jump step (Eureka!, exoTEDRF, Tiberius, ExoTiC-JEDI, FIREFLy, transitspectroscopy), per instrument: threshold, method, or skip plus time-domain outlier rejection? Give the cited values.
4. What single rule should this survey adopt for all seven modes, so that the cosmic-ray flagging does not depend on how the archive segments a visit? Candidates: (a) two-point-difference on every file (`minimum_sigclip_groups` above any file's integration count) with the thresholds of the published files (15/10, or one value); (b) keep sigma clipping but with a low threshold (which value? what about real transit signal: ingress and egress change the flux by about 1 % inside one file, and bright pixels); (c) skip the jump step and rely on the time-domain outlier rejection in Stage 3/4; (d) something else. State the risks of each for few-group ramps (NIRSpec bright stars with 3-6 groups, NIRCam, MIRI with many groups, SOSS), for false positives on the trace, and for transit-depth bias. Give one recommendation and how confident you are.
5. What test on the WASP-15b data would best confirm the choice?

Answer in plain technical English, numbered as above, under about 900 words, with sources (file:line for code, arXiv ids or URLs for papers and issues). Say "not verified" where you could not check.
