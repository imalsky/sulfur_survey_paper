"""List the JWST observations of program 3838 from MAST."""

from astroquery.mast import Observations

Observations.TIMEOUT = 60
for pid in ["3838"]:
    t = Observations.query_criteria(obs_collection="JWST", proposal_id=pid)
    print(pid, len(t))
    for r in t:
        print(
            r["target_name"],
            r["instrument_name"],
            r["filters"],
            r["obs_id"][:45],
            r["calib_level"],
            r["t_obs_release"],
            r["obs_title"][:60],
        )
