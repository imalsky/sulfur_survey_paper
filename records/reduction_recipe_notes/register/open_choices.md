# Open reduction choices

Written by `build_register.py` from `choice_register.csv`. A mode's runs start when it has no row here.

## G395H

- 333 rows: 61 housekeeping, 19 inactive, 13 open, 20 ours, 220 settled

- S2 `skip_imprint_subtract`: ours ``, default ``, recipe `True x6`, other `True x24`. open: needs a test.
- S2 `skip_msa_flagging`: ours ``, default ``, recipe `True x6`, other `True x24`. open: needs a test.
- S2 `slit_y_high`: ours ``, default `50`, recipe `None x6`, other `50 x24`. open: needs a test. Sets the rows of the 2D cut-out.
- S2 `slit_y_low`: ours ``, default `-1`, recipe `None x6`, other `-1 x24`. open: needs a test. Sets the rows of the 2D cut-out.
- S3 `median_thresh`: ours `5`, default `5`, recipe `5 x6; 3 x2`, other `5 x24`. open: needs Astra.
- S4 `mad_sigma`: ours `15`, default `7`, recipe ``, other ``. open: needs Astra. Eureka! 1.4 tests the MAD against a rolling median: the nearest setting, not identical. On WASP-166b 15/20 masks 3 of 1274 columns and none in the outlier bin; 7/21 masks 18, with two of that bin's three bad columns. Mayo et al. 2025 (App. A.4) masked 10 columns by hand.
- S4 `minmu`: ours `0.2`, default `0.1`, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test (repair of Eureka! 1.4)`: ours `runs on every row`, default ``, recipe `as shipped it never acts on NIRSpec; its developers keep that default`, other ``. open: needs Astra.
- Extraction `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: needs Astra. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only.
- Extraction `Light from a companion star`: ours `no correction`, default ``, recipe ``, other ``. open: needs Astra.
- Fit `Correlated noise`: ours `the binning curve of the residuals is listed per visit; errors are not inflated for it`, default ``, recipe `some papers inflate by a red-noise factor`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## G395M

- 333 rows: 61 housekeeping, 19 inactive, 13 open, 22 ours, 218 settled

- S2 `skip_imprint_subtract`: ours ``, default ``, recipe `True x6`, other `True x2`. open: needs a test.
- S2 `skip_msa_flagging`: ours ``, default ``, recipe `True x6`, other `True x2`. open: needs a test.
- S2 `slit_y_high`: ours ``, default `50`, recipe `None x6`, other `50 x2`. open: needs a test. Sets the rows of the 2D cut-out.
- S2 `slit_y_low`: ours ``, default `-1`, recipe `None x6`, other `-1 x2`. open: needs a test. Sets the rows of the 2D cut-out.
- S3 `median_thresh`: ours `5`, default `5`, recipe `5 x6; 3 x2`, other `5 x2`. open: needs Astra.
- S4 `mad_sigma`: ours `15`, default `7`, recipe ``, other ``. open: needs Astra. Eureka! 1.4 tests the MAD against a rolling median: the nearest setting, not identical. On WASP-166b 15/20 masks 3 of 1274 columns and none in the outlier bin; 7/21 masks 18, with two of that bin's three bad columns. Mayo et al. 2025 (App. A.4) masked 10 columns by hand.
- S4 `minmu`: ours `0.2`, default `0.1`, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test (repair of Eureka! 1.4)`: ours `runs on every row`, default ``, recipe `as shipped it never acts on NIRSpec; its developers keep that default`, other ``. open: needs Astra.
- Extraction `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: needs Astra. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only.
- Extraction `Light from a companion star`: ours `no correction`, default ``, recipe ``, other ``. open: needs Astra.
- Fit `Correlated noise`: ours `the binning curve of the residuals is listed per visit; errors are not inflated for it`, default ``, recipe `some papers inflate by a red-noise factor`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## PRISM

- 325 rows: 58 housekeeping, 240 open, 9 ours, 18 settled

- 229 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: needs Astra. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only.
- Extraction `Light from a companion star`: ours `no correction`, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Fit `Correlated noise`: ours `the binning curve of the residuals is listed per visit; errors are not inflated for it`, default ``, recipe `some papers inflate by a red-noise factor`, other ``. open: needs Astra.
- After the fit `Saturated range`: ours `dropped, not recovered`, default ``, recipe `the ERS papers drop or recover it`, other ``. open: needs Astra. The rule for which columns is not written yet.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## NIRCam

- 333 rows: 58 housekeeping, 248 open, 9 ours, 18 settled

- 236 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: needs Astra. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only.
- Extraction `Light from a companion star`: ours `no correction`, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Fit `Correlated noise`: ours `the binning curve of the residuals is listed per visit; errors are not inflated for it`, default ``, recipe `some papers inflate by a red-noise factor`, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## SOSS

- 296 rows: 54 housekeeping, 215 open, 9 ours, 18 settled

- 203 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: needs Astra. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only.
- Extraction `Light from a companion star`: ours `no correction`, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Fit `Correlated noise`: ours `the binning curve of the residuals is listed per visit; errors are not inflated for it`, default ``, recipe `some papers inflate by a red-noise factor`, other ``. open: needs Astra.
- Extraction `Order overlap, background step, zeroth-order contaminants`: ours ``, default ``, recipe `exoTEDRF and others treat each`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.

## MIRI

- 319 rows: 58 housekeeping, 234 open, 9 ours, 18 settled

- 220 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `A column beside a dead pixel on the trace`: ours `no rule yet`, default ``, recipe `Mayo et al. 2025 (WASP-166b, App. A.4) mask 10 columns by hand`, other ``. open: needs Astra. Rerun from raw data with both repairs: detector columns 1096 and 1097 keep depths of 5116 and 3930 ppm against 3059 +- 275 around them. The gain repair fixed the flux of 1094 and 1095 only.
- Extraction `Light from a companion star`: ours `no correction`, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Fit `Correlated noise`: ours `the binning curve of the residuals is listed per visit; errors are not inflated for it`, default ``, recipe `some papers inflate by a red-noise factor`, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- After the fit `Red limit`: ours ``, default ``, recipe `papers adopt limits between 10 and 12 um`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
- Data `A visit without a complete transit`: ours `no rule yet`, default ``, recipe `Chubb et al. 2026 fix HD 209458b's geometry from outside the MIRI visit`, other ``. open: maintainer. The audit proposes: such a visit never goes through the free-orbit fit.
- After the fit `Red limit of the science range`: ours `not set`, default ``, recipe `12 um (Powell, Grant, Chubb), 10.5 um (Bell), 10 um (Gao; a WASP-39b retrieval)`, other ``. open: maintainer. The full 5-12 um spectrum is still extracted and reported.
