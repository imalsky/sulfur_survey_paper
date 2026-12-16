# Open reduction choices

Written by `build_register.py` from `choice_register.csv`. A mode's runs start when it has no row here.

## G395H

- 334 rows: 61 housekeeping, 19 inactive, 22 ours, 232 settled


## G395M

- 334 rows: 61 housekeeping, 19 inactive, 23 ours, 231 settled


## PRISM

- 327 rows: 58 housekeeping, 233 open, 9 ours, 27 settled

- 229 control-file settings wait for this mode's template.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours ``, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## NIRCam

- 335 rows: 58 housekeeping, 242 open, 9 ours, 26 settled

- 236 control-file settings wait for this mode's template.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours ``, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## SOSS

- 298 rows: 54 housekeeping, 208 open, 9 ours, 27 settled

- 203 control-file settings wait for this mode's template.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours ``, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.

## MIRI

- 322 rows: 58 housekeeping, 226 open, 9 ours, 29 settled

- 220 control-file settings wait for this mode's template.
- Extraction `Gain map cut on this instrument`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Extraction `Median-frame outlier test on this mode`: ours ``, default ``, recipe ``, other ``. open: needs a test.
- Fit `Baseline`: ours `the same rule`, default ``, recipe `PRISM (Kepler-12b), NIRCam and MIRI papers fit exponential ramps`, other ``. open: needs Astra.
- Fit `Decorrelation against trace position and width`: ours ``, default ``, recipe ``, other ``. open: needs Astra.
- Star `Dilution by the planet's own thermal emission`: ours `no correction`, default ``, recipe `ignored below 5 um; can matter in the mid-infrared for hot planets`, other ``. open: needs Astra.
- Light curves `Limb-darkening passband of a bin beside a gap`: ours ``, default ``, recipe ``, other ``. open: needs a test. Raised by the SOSS and MIRI audit, section 8.4.
