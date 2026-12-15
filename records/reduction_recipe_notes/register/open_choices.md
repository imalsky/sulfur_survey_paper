# Open reduction choices

Written by `build_register.py` from `choice_register.csv`. A mode's runs start when it has no row here.

## G395H

- 333 rows: 61 housekeeping, 19 inactive, 9 open, 20 ours, 224 settled

- S2 `slit_y_high`: ours ``, default `50`, recipe `None x6`, other `50 x24`. open: needs a test. Sets the rows of the 2D cut-out.
- S2 `slit_y_low`: ours ``, default `-1`, recipe `None x6`, other `-1 x24`. open: needs a test. Sets the rows of the 2D cut-out.
- S4 `mad_sigma`: ours `15`, default `7`, recipe ``, other ``. open: maintainer. On WASP-166b 15/20 masks 3 of 1274 columns and none in the outlier bin; Eureka!'s default 7/21 masks 18, with two of that bin's three bad columns. The outside review (records/reduction_recipe_notes/reviews/g395_open_choices.md, Q2) proposes 7/21 plus a mask of every column with a permanently flagged pixel within one row of the trace, widened by one column: no paper states that rule.
- S4 `minmu`: ours `0.2`, default `0.1`, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test (repair of Eureka! 1.4)`: ours `runs on every row`, default ``, recipe `as shipped the test fails on rows with masked pixels; Crouzet et al. 2025 (HAT-P-12b), section 3.1.1, find bad pixels with "a running median along rows"`, other ``. open: needs Astra. The outside review (records/reduction_recipe_notes/reviews/g395_open_choices.md, Q1) verified both defects and keeps both repairs. The repair is on in the driver (5 sigma, window 13, five passes). It is not Eureka!'s default and it changes Stage 3, so Stages 1-3 wait for this row.
- Light curves `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: maintainer. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only. Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace peak (outlier_bins/static_dq_columns.py). The rule proposed for it is in the mad_sigma row. The mask acts in Stage 4, so the choice does not hold back Stages 1-3.
- Star `Light from a companion star`: ours `no correction`, default ``, recipe `no paper on these G395 visits corrects for it; WASP-39b: dilution fixed to 1 (Carter et al. 2024)`, other ``. open: maintainer. Every known companion is outside the 1.6 arcsec aperture, except a candidate: Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2) report a spectroscopic candidate of 4000 K within 54 au of HAT-P-26, not seen in imaging. If real and in the aperture it would dilute 3-5 um depths by about a quarter [E, the review's blackbody estimate]. A correction would act on the fitted depths, so the choice does not hold back Stages 1-3.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## G395M

- 333 rows: 61 housekeeping, 19 inactive, 9 open, 22 ours, 222 settled

- S2 `slit_y_high`: ours ``, default `50`, recipe `None x6`, other `50 x2`. open: needs a test. Sets the rows of the 2D cut-out.
- S2 `slit_y_low`: ours ``, default `-1`, recipe `None x6`, other `-1 x2`. open: needs a test. Sets the rows of the 2D cut-out.
- S4 `mad_sigma`: ours `15`, default `7`, recipe ``, other ``. open: maintainer. On WASP-166b 15/20 masks 3 of 1274 columns and none in the outlier bin; Eureka!'s default 7/21 masks 18, with two of that bin's three bad columns. The outside review (records/reduction_recipe_notes/reviews/g395_open_choices.md, Q2) proposes 7/21 plus a mask of every column with a permanently flagged pixel within one row of the trace, widened by one column: no paper states that rule.
- S4 `minmu`: ours `0.2`, default `0.1`, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test (repair of Eureka! 1.4)`: ours `runs on every row`, default ``, recipe `as shipped the test fails on rows with masked pixels; Crouzet et al. 2025 (HAT-P-12b), section 3.1.1, find bad pixels with "a running median along rows"`, other ``. open: needs Astra. The outside review (records/reduction_recipe_notes/reviews/g395_open_choices.md, Q1) verified both defects and keeps both repairs. The repair is on in the driver (5 sigma, window 13, five passes). It is not Eureka!'s default and it changes Stage 3, so Stages 1-3 wait for this row.
- Light curves `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: maintainer. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only. Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace peak (outlier_bins/static_dq_columns.py). The rule proposed for it is in the mad_sigma row. The mask acts in Stage 4, so the choice does not hold back Stages 1-3.
- Star `Light from a companion star`: ours `no correction`, default ``, recipe `no paper on these G395 visits corrects for it; WASP-39b: dilution fixed to 1 (Carter et al. 2024)`, other ``. open: maintainer. Every known companion is outside the 1.6 arcsec aperture, except a candidate: Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2) report a spectroscopic candidate of 4000 K within 54 au of HAT-P-26, not seen in imaging. If real and in the aperture it would dilute 3-5 um depths by about a quarter [E, the review's blackbody estimate]. A correction would act on the fitted depths, so the choice does not hold back Stages 1-3.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## PRISM

- 325 rows: 58 housekeeping, 239 open, 9 ours, 19 settled

- 229 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: maintainer. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only. Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace peak (outlier_bins/static_dq_columns.py). The rule proposed for it is in the mad_sigma row. The mask acts in Stage 4, so the choice does not hold back Stages 1-3.
- Star `Light from a companion star`: ours `no correction`, default ``, recipe `no paper on these G395 visits corrects for it; WASP-39b: dilution fixed to 1 (Carter et al. 2024)`, other ``. open: maintainer. Every known companion is outside the 1.6 arcsec aperture, except a candidate: Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2) report a spectroscopic candidate of 4000 K within 54 au of HAT-P-26, not seen in imaging. If real and in the aperture it would dilute 3-5 um depths by about a quarter [E, the review's blackbody estimate]. A correction would act on the fitted depths, so the choice does not hold back Stages 1-3.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- After the fit `Saturated range`: ours `dropped, not recovered`, default ``, recipe `the ERS papers drop or recover it`, other ``. open: needs Astra. The rule for which columns is not written yet.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## NIRCam

- 333 rows: 58 housekeeping, 247 open, 9 ours, 19 settled

- 236 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: maintainer. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only. Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace peak (outlier_bins/static_dq_columns.py). The rule proposed for it is in the mad_sigma row. The mask acts in Stage 4, so the choice does not hold back Stages 1-3.
- Star `Light from a companion star`: ours `no correction`, default ``, recipe `no paper on these G395 visits corrects for it; WASP-39b: dilution fixed to 1 (Carter et al. 2024)`, other ``. open: maintainer. Every known companion is outside the 1.6 arcsec aperture, except a candidate: Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2) report a spectroscopic candidate of 4000 K within 54 au of HAT-P-26, not seen in imaging. If real and in the aperture it would dilute 3-5 um depths by about a quarter [E, the review's blackbody estimate]. A correction would act on the fitted depths, so the choice does not hold back Stages 1-3.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## SOSS

- 296 rows: 54 housekeeping, 214 open, 9 ours, 19 settled

- 203 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: maintainer. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only. Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace peak (outlier_bins/static_dq_columns.py). The rule proposed for it is in the mad_sigma row. The mask acts in Stage 4, so the choice does not hold back Stages 1-3.
- Star `Light from a companion star`: ours `no correction`, default ``, recipe `no paper on these G395 visits corrects for it; WASP-39b: dilution fixed to 1 (Carter et al. 2024)`, other ``. open: maintainer. Every known companion is outside the 1.6 arcsec aperture, except a candidate: Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2) report a spectroscopic candidate of 4000 K within 54 au of HAT-P-26, not seen in imaging. If real and in the aperture it would dilute 3-5 um depths by about a quarter [E, the review's blackbody estimate]. A correction would act on the fitted depths, so the choice does not hold back Stages 1-3.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Extraction `Order overlap, background step, zeroth-order contaminants`: ours ``, default ``, recipe `exoTEDRF and others treat each`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## MIRI

- 319 rows: 58 housekeeping, 233 open, 9 ours, 19 settled

- 220 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: maintainer. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only. Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace peak (outlier_bins/static_dq_columns.py). The rule proposed for it is in the mad_sigma row. The mask acts in Stage 4, so the choice does not hold back Stages 1-3.
- Star `Light from a companion star`: ours `no correction`, default ``, recipe `no paper on these G395 visits corrects for it; WASP-39b: dilution fixed to 1 (Carter et al. 2024)`, other ``. open: maintainer. Every known companion is outside the 1.6 arcsec aperture, except a candidate: Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2) report a spectroscopic candidate of 4000 K within 54 au of HAT-P-26, not seen in imaging. If real and in the aperture it would dilute 3-5 um depths by about a quarter [E, the review's blackbody estimate]. A correction would act on the fitted depths, so the choice does not hold back Stages 1-3.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- After the fit `Red limit`: ours ``, default ``, recipe `papers adopt limits between 10 and 12 um`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.
- After the fit `Red limit of the science range`: ours `not set`, default ``, recipe `12 um (Powell, Grant, Chubb), 10.5 um (Bell), 10 um (Gao; a WASP-39b retrieval)`, other ``. open: maintainer. The full 5-12 um spectrum is still extracted and reported.
