Task: propose the final sample for a homogeneous JWST transmission survey of sulfur (S/O) in hot giant planets, about 20 planets, as ONE ranked table: every candidate, best first, continued down past the point where a planet should no longer be used. Read only; edit nothing.

Files (repo vulcan-retrieval, paths relative to it):
- scratch/survey_decisions/sample_check/: candidates.csv (804 planets with mass, Teq, host Teff, cuts, public JWST full-transit observations and their phase-checked event type), passing_not_in_survey.csv, near_miss.txt, cuts_1to4.csv, mast_*.csv (MAST observation lists per mode, with release dates), ephem.csv, wasp52b/wasp80b inventories.
- scratch/survey_decisions/mast_inventory/inventory.md and inventory.csv.
- scratch/survey_decisions/literature/answers.md, scratch/survey_decisions/obliquity/obliquity.csv, scratch/survey_decisions/hosts_params/.
- scratch/paper_tests/plan/survey_methodology.md (its planet table and "Planets not added"), survey_prelaunch_handoff.md.
- notes.md: grep "Candidates not yet in", "Left out", "the sample rules", "spot".
- runs/survey/*_all.yaml: the 14 planets now in.

The rules (one rule for all planets): mass 0.05-1.5 Jupiter masses (fixed mass in the fit, so a well-measured mass); Teq about 700-1800 K; data reaching 2.8-5 um (SO2 4.05 um, H2S 3.7-4.0 um) from NIRSpec G395H/G395M/PRISM or NIRCam grism transits, which will all be reduced in-house (so a published spectrum is NOT required); NIRISS SOSS and MIRI LRS used only as published spectra; drop a planet whose own JWST paper prefers unocculted starspots at >= 3 sigma on those data; no H- planets (no H- opacity in the model); CS2 now has an opacity table. Only transits of the named planet count (eclipses and other planets' transits do not).

Columns: rank, planet, mass (MJ, and its precision), Teq, host SpT/Teff and activity flag, public NIRSpec/NIRCam transits (program/obs/mode), NIRISS and MIRI LRS (public, published, or exclusive until a date), an estimate of S/O information (e.g. the scale height-based depth of a 1-scale-height feature in ppm against the typical bin error, from Rp, Rs, Teq, mass; say how you estimate it), spot-rule status, and the reason it ranks where it does or stops being usable. Mark the 14 current planets. Flag any current planet that should not be in, and any whose data have issues (saturation, partial transits, slit losses).

Label claims verified (read in a file, cite path:line) or inferred. Under 1200 words plus the table. End with: the recommended ~20, the next 5 reserves, and which MIRI data to request or wait for.
