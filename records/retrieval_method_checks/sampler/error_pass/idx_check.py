"""Check that the cloud parameters of the retrieval reach the radiative transfer in the right place.

For each combination of cloud model, H-minus, stellar contamination and nuisance setting, builds the configuration,
checks that the cloud parameters form one contiguous block, and passes a labelled cloud vector through
RetrievalForward.rt_depth to a stub radiative-transfer function, printing the keyword arguments it receives.
Reads the test configuration of vulcan-retrieval.
"""

import os, sys, itertools

os.environ["JAX_PLATFORMS"] = "cpu"
sys.dont_write_bytecode = True
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/tests")
import numpy as np, jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from types import SimpleNamespace
import conftest as T
from retrieval_framework import config_schema as C
from retrieval_framework.retrieval_forward import RetrievalForward

bad = 0
for cm, hm, st, integ, frac in itertools.product(
    ["powerlaw", "deck", "mie", "powerlaw_mie", "none"], [False, True], [False, True], [False, True], [True]
):
    over = dict(
        prior_cloud_fraction=(0.0, 1.0),
        prior_log10X_hminus=(-14.0, -6.0),
        het_visits=(("SYNTH",),),
        cloud_model=cm,
        infer_hminus=hm,
        stellar_contamination=st,
        integrate_nuisance=integ,
        infer_cloud_fraction=frac,
    )
    try:
        cfg = T.case_config(**over)
        C.validate_config(cfg) if cm != "none" else None
    except Exception as e:
        print(cm, hm, st, integ, "cfg refused:", str(e)[:90])
        continue
    specs = C.specs_from_config(cfg, groups=["SYNTH"])
    names = [s.name for s in specs]
    kinds = [s.kind for s in specs]
    cl = [i for i, k in enumerate(kinds) if k == "cloud"]
    contiguous = cl == list(range(cl[0], cl[-1] + 1))
    block = [names[i] for i in cl]
    # emulate rt_depth slicing with a labelled cloud vector
    vec = jnp.asarray(np.arange(len(cl), dtype=float))
    fwd = object.__new__(RetrievalForward)
    fwd._cfg = cfg
    seen = {}

    def depth_r(vmr, vh2, T, mm, lnR0, vmr_he=None, **kw):
        """Record the keyword arguments and return a depth that is 1 if a cloud argument was passed, else 0."""
        seen[len(seen)] = {k: (None if v is None else np.asarray(v).tolist()) for k, v in kw.items()}
        return jnp.zeros(2) + (1.0 if "cloud" in kw or "aerosol" in kw or "deck" in kw else 0.0)

    fwd.rt = SimpleNamespace(transmission_depth_r=depth_r)
    try:
        d = fwd.rt_depth((None,) * 5, 0.0, vec, 0.0)
    except Exception as e:
        print(cm, hm, st, integ, "rt_depth error:", repr(e)[:100])
        bad += 1
        continue
    phi_pos = block.index("cloud_fraction") if "cloud_fraction" in block else None
    expected_phi = float(phi_pos)
    # reconstruct phi from output: d = phi*1 + (1-phi)*0 if cloudy call tagged, else n/a
    got_cloudy = seen[0]
    got_clear = seen[1] if 1 in seen else None
    print(
        f"{cm:13s} hm={hm!s:5} star={st!s:5} integ={integ!s:5} block={block} contiguous={contiguous} "
        f"phi_pos={phi_pos} out_phi={float(d[0]):.0f} cloudy_kw={got_cloudy} clear_kw={got_clear}"
    )
