"""Compare the spectrum of an injected run with the spectrum of the unchanged run, bin by bin.

usage: compare_injection.py ORIG_SPECTRUM_CSV INJECTED_SPECTRUM_CSV DEPTH_TABLE_CSV OUT_CSV

The two spectra are driver products (columns wave_low, wave_hig, rp/rs and its two errors, in microns and as
a radius ratio). DEPTH_TABLE_CSV is the injected depth change (wave_um, delta_depth_ppm). The recovered change
of a bin is the depth of the injected run minus the depth of the unchanged run; the expected change is the
mean of the table over the bin. Prints the mean and the slope of recovered minus expected, and the contrast of
each feature of the structured table, in ppm. Errors are standard errors from the scatter of the bins: both
runs share their photons, so the bin errors of the fits do not apply to the difference.
"""

import pathlib
import sys

import numpy as np
import pandas as pd

PPM = 1.0e6
EDGE_TOL_UM = 1.0e-6  # the two runs use the same bin grid
# (centre um, half-width of the band read on the feature, half-width of the gap to the continuum bands) in um
FEATURE_BANDS = ((4.05, 0.04, 0.12), (4.30, 0.08, 0.24))


def spectrum(path: pathlib.Path) -> pd.DataFrame:
    """Bin edges in microns and depths in ppm of one driver spectrum file."""
    d = pd.read_csv(path)
    return pd.DataFrame({"lo": d["wave_low"], "hi": d["wave_hig"], "depth_ppm": d["rp/rs"] ** 2 * PPM})


def main() -> None:
    """Write the per-bin table and print the summary."""
    orig, injected = spectrum(pathlib.Path(sys.argv[1])), spectrum(pathlib.Path(sys.argv[2]))
    table = pd.read_csv(sys.argv[3])
    if (
        len(orig) != len(injected)
        or np.abs(orig[["lo", "hi"]].to_numpy() - injected[["lo", "hi"]].to_numpy()).max() > EDGE_TOL_UM
    ):
        raise ValueError(f"the two spectra are on different bins: {len(orig)} and {len(injected)} rows")
    wave, change = table["wave_um"].to_numpy(), table["delta_depth_ppm"].to_numpy()
    expected = np.array([change[(wave >= a) & (wave < b)].mean() for a, b in zip(orig["lo"], orig["hi"], strict=True)])
    mid = 0.5 * (orig["lo"] + orig["hi"]).to_numpy()
    recovered = (injected["depth_ppm"] - orig["depth_ppm"]).to_numpy()
    out = pd.DataFrame(
        {"wave_low": orig["lo"], "wave_hig": orig["hi"], "expected_ppm": expected, "recovered_ppm": recovered}
    )
    out.to_csv(sys.argv[4], index=False, float_format="%.3f")

    miss = recovered - expected
    ok = np.isfinite(miss)
    n = int(ok.sum())
    coef, cov = np.polyfit(mid[ok] - mid[ok].mean(), miss[ok], 1, cov=True)
    print(f"bins {n} of {len(miss)}; expected change {expected[ok].min():.1f} to {expected[ok].max():.1f} ppm")
    print(
        f"recovered minus expected: mean {miss[ok].mean():+.1f} +- {miss[ok].std(ddof=1) / np.sqrt(n):.1f} ppm, "
        f"rms {miss[ok].std(ddof=1):.1f} ppm, largest {np.abs(miss[ok]).max():.1f} ppm"
    )
    print(f"slope of recovered minus expected: {coef[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm/um")
    for centre, half, gap in FEATURE_BANDS:
        on = ok & (np.abs(mid - centre) <= half)
        off = ok & (np.abs(mid - centre) > gap) & (np.abs(mid - centre) <= gap + 2 * half)
        if on.sum() == 0 or off.sum() == 0:
            continue
        want = expected[on].mean() - expected[off].mean()
        got = recovered[on].mean() - recovered[off].mean()
        err = (
            np.hypot(miss[on].std(ddof=1) / np.sqrt(on.sum()), miss[off].std(ddof=1) / np.sqrt(off.sum()))
            if on.sum() > 1
            else np.nan
        )
        print(
            f"feature at {centre:.2f} um: contrast expected {want:+.1f}, recovered {got:+.1f} +- {err:.1f} ppm "
            f"({int(on.sum())} bins on, {int(off.sum())} off)"
        )


if __name__ == "__main__":
    main()
