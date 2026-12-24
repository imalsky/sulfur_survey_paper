"""HAT-P-12b MIRI on TEATRO's own bins: the pass bar, as compare.py computes it."""
import sys
from pathlib import Path

RUN = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12_teatro_new/run")
sys.path.insert(0, str(RUN / "code/reduction_pipeline"))
import compare as c  # noqa: E402

s = c.load_settings("HAT-P-12b_MIRI_LRS", "mirimage")
fits = c.fitted_rp(RUN / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS", "mirimage", "pub", s["nwalkers"], s["nsteps"] - s["nburn"])
g = c.group_bar(fits, "mirimage", str(RUN / s["pub_file"]), s["fit_band_um"])
wave, d_pub, e_pub, d_ours, e_ours, resid = g.pop("_plot")
g.pop("_fits")
print(s["pub_file"])
for k, v in g.items():
    print(k, v)
print("shortest depth chain", fits.chain_over_tau.min())
for row in zip(wave, d_ours * 1e6, e_ours * 1e6, d_pub * 1e6, e_pub * 1e6, resid):
    print("%.3f um ours %.0f +- %.0f published %.0f +- %.0f resid %+.2f" % row)
