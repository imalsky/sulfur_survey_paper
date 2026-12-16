# Open reduction choices

Written by `build_register.py` from `choice_register.csv`. A mode's runs start when it has no row here.

## G395H

- 333 rows: 61 housekeeping, 19 inactive, 4 open, 20 ours, 229 settled

- S2 `slit_y_high`: ours ``, default `50`, recipe `None x6`, other `50 x24`. open: needs a test. Sets the rows of the 2D cut-out.
- S2 `slit_y_low`: ours ``, default `-1`, recipe `None x6`, other `-1 x24`. open: needs a test. Sets the rows of the 2D cut-out.
- S4 `minmu`: ours `0.2`, default `0.1`, recipe ``, other ``. open: needs a test.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## G395M

- 333 rows: 61 housekeeping, 19 inactive, 4 open, 22 ours, 227 settled

- S2 `slit_y_high`: ours ``, default `50`, recipe `None x6`, other `50 x2`. open: needs a test. Sets the rows of the 2D cut-out.
- S2 `slit_y_low`: ours ``, default `-1`, recipe `None x6`, other `-1 x2`. open: needs a test. Sets the rows of the 2D cut-out.
- S4 `minmu`: ours `0.2`, default `0.1`, recipe ``, other ``. open: needs a test.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## PRISM

- 325 rows: 58 housekeeping, 236 open, 9 ours, 22 settled

- 229 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- After the fit `Saturated range`: ours `dropped, not recovered`, default ``, recipe `the ERS papers drop or recover it`, other ``. open: needs Astra. The rule for which columns is not written yet.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## NIRCam

- 333 rows: 58 housekeeping, 244 open, 9 ours, 22 settled

- 236 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## SOSS

- 296 rows: 54 housekeeping, 210 open, 9 ours, 23 settled

- 203 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## MIRI

- 319 rows: 58 housekeeping, 228 open, 9 ours, 24 settled

- 220 control-file settings wait for this mode's template.
- Data `Integrations trimmed at the start`: ours ``, default ``, recipe `PRISM: Kepler-12b's paper trims 15 minutes; MIRI and NIRCam papers trim a settling ramp`, other ``. open: needs Astra.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Light curves `Fixed limb darkening in this mode`: ours ``, default ``, recipe `Kepler-12b's paper fits empirical coefficients; SOSS papers often fit them`, other ``. open: needs Astra.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours `bins of one fit are contiguous`, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
