"""Step 3: is integration 443 a one-off? Every SOSS visit's exoTEDRF Stage 3 spectra on disk: integrations in which
more than 20 columns of an order carry an error below 0.1 of that column's median (zero included).
Writes logs/s6_other_visits.log."""

import glob

import numpy as np
from astropy.io import fits

import fitlib as F

HERE = F.Path(__file__).resolve().parent
lines = []
for f in sorted(
    glob.glob(
        f"{F.PAPER}/data/inhouse_reductions/*SOSS*/exotedrf/secondpass/pipeline_outputs_directory/"
        "Stage3/*box_spectra_fullres.fits"
    )
):
    visit = f.split("/inhouse_reductions/")[1].split("/")[0]
    with fits.open(f) as h:
        for o in (1, 2):
            e = h[f"Flux Err O{o}"].data
            with np.errstate(invalid="ignore", divide="ignore"):
                rel = e / np.nanmedian(e, axis=0)
            n = np.sum(rel < 0.1, axis=1)
            bad = np.flatnonzero(n > 20)
            lines.append(
                f"{visit} order {o}: {e.shape[0]} integrations; with >20 columns of err < 0.1 median: "
                f"{bad.tolist()} (columns: {n[bad].tolist()})"
            )
(HERE / "logs/s6_other_visits.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
