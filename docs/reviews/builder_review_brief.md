You are an independent code reviewer. Read-only: change no file. Two pieces of code have had no independent read. Review both for correctness bugs, and for places where the code does not do what the rules say. Do not review style.

Workspace: the VULCAN_Project root

PART 1. The retrieval spec builder of a JWST transmission-spectrum survey.
Files: sulfur_survey_paper/code/retrieval_spec_builder/planets.py, build_survey.py, spec_template.yaml.
Rules it must follow: sulfur_survey_paper/methods.md (the sample table and the sections on data, the fit input and MIRI) and sulfur_survey_paper/extensive_methods.md (same headings, more detail).
Check, each against the primary files:
 a. Does planets.py list exactly the planets and visits of the methods.md sample table (15 planets; in-house NIRSpec and NIRCam visits; published NIRISS SOSS and MIRI LRS visits)? Report every visit that is in one and not the other, and every wrong program/observation number, instrument or source file.
 b. load() in build_survey.py: for each source kind, are the columns read correctly, and is the conversion from radius ratio to depth and its error right (depth = r^2, error = 2 r e, with the two one-sided errors averaged)? Check each published file format against the file on disk where the path resolves (sulfur_survey_paper/data/published_spectra/, vulcan-retrieval/data/survey/).
 c. The MIRI rule (only bins that lie wholly inside 5.0 to 10.0 um), the overlap rule between groups, the choice of the reference group for offsets, and the handling of a product with no bin left: any case where a bin is wrongly kept or dropped, or where a group gets no offset parameter or two?
 d. A case with a missing in-house spectrum must be refused with nothing written. Is there any path that writes a partial case, or silently falls back to a published spectrum?
 e. The in-house file names that planets.py expects (the stems, for example G395H_NRS1) against what sulfur_survey_paper/code/reduction_pipeline/reduce.py writes today. List every mismatch.
 f. spec_template.yaml: is every molecule in its list backed by an opacity table that the forward model can load (vulcan-forward/src/vulcan_forward, vulcan-retrieval/data)? Is any setting in the template in conflict with methods.md (live points, effective samples, Tint prior floor, step cap, cloud model)?

PART 2. The end-of-run cold spot-check of the retrieval.
Repository: vulcan-retrieval. Commits b222a6c and 7cca28e (git show them). Files: src/retrieval_framework/warm_checks.py, constants.py (SPOT_CHECK_*), tests/test_run_nautilus_main.py, tests/test_nautilus_report.py, docs/method.md "Warm starts".
An earlier review covered the statistic of b222a6c. Review what came after it: the guard on the reweighting's effective sample share (SPOT_CHECK_MIN_ESS_FRAC), the new tests, and the report line. Is the guard computed on the right rows? Can a run pass with zero certified rows, or with NaN in a shift? Do the new tests fail if the guard or the mean-shift judgement is removed?

Answer format: a numbered list of findings, most severe first. For each: file and line, what is wrong, a concrete input that shows it, and the fix in one sentence. Mark each as CONFIRMED (you ran or traced it) or SUSPECTED. End with a short list of what you checked and found correct. If you find nothing in a part, say so.
