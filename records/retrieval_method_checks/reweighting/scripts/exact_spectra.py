"""Binned depths and d depth / d lnR0 of a run's picked rows with exact random-overlap mixing.

    python exact_spectra.py NAME [NAME ...]      writes out/<NAME>.npz (mu, dmu)

vulcan-forward 0.42.0 and later mixes exactly by itself; exactmix.py gives an older engine the same mixing.

The bins are the run's own, written back to CSV files from its observations.npz, so later changes of the survey spectra
do not matter. The first rows are also run with the engine's own mixing and compared with the saved spectra.
"""
import json
import subprocess
import sys
import time
from dataclasses import fields
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS, REPO = HERE.parent / "runs", HERE.parents[2]
DLNR0 = 0.004  # the step of the saved spectra's own derivative


def write_bins(name, d):
    """Write the run's fitted bins under its product names; returns the folder."""
    o, folder = np.load(RUNS / name / "observations.npz"), HERE / "obs" / name
    folder.mkdir(parents=True, exist_ok=True)
    for g, files in d["obs_products"].items():
        q = o["group"].astype(str) == g
        rp = np.sqrt(o["depth"][q])
        e = o["sigma"][q] / (2 * rp)
        rows = zip(o["wl"][q], o["wl_lo"][q], o["wl_hi"][q], rp, e, e)
        text = ",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih\n"
        (folder / files[0]).write_text(text + "".join(f"{i}," + ",".join(repr(float(v)) for v in r) + "\n" for i, r in enumerate(rows)))
    return folder


def one(name):
    from retrieval_framework import config_schema as C

    run = RUNS / name
    d = json.loads((run / "config.nas.json").read_text())
    kw = {k: tuple(v) if isinstance(v, list) else v for k, v in ({"infer_lnM": False, "c_o_prior_shape": "linear"} | d).items() if k in {f.name for f in fields(C.Config)}}
    same = (REPO / d["vulcan_cfg_name"]).read_bytes() == (run / "vulcan_cfg.yaml").read_bytes()
    kw.update(vulcan_cfg_name=d["vulcan_cfg_name"] if same else str(run / "vulcan_cfg.yaml"), out_dir=HERE / "out", obs_dir=write_bins(name, d))
    cfg = C.Config(**kw)
    C.export_network(cfg)
    import exactmix
    import jax.numpy as jnp
    import vulcan_forward
    from retrieval_framework import pipeline as P

    r, obs = (np.load(run / f) for f in ("rows.npz", "observations.npz"))
    s = np.load(run / "spectra.npz") if (run / "spectra.npz").exists() else None  # a wide draw of rows has none
    n = len(r["Y"]) if s is None else len(s["mu"])
    th, Y, b = (r if s is None or "theta" not in s.files else s)["theta"][:n], r["Y"][:n], 10 if "MIRI" in cfg.combo else 64

    def build():
        p = P.build_pipeline(cfg)
        assert np.allclose(np.asarray(p.obs["wl"]), obs["wl"], rtol=0, atol=1e-9)
        return p

    def depths(p, t, m):
        rows = [np.minimum(np.arange(i, i + b), m - 1) for i in range(0, m, b)]
        return np.concatenate([np.asarray(p.observed_depth_from_y_jit(jnp.asarray(Y[q]), jnp.asarray(t[q])), float) for q in rows])[:m]

    if s is not None:
        p = build()
        print(name, "engine now against the saved spectra, max ppm", np.abs(depths(p, th, b) - s["mu"][:b]).max() * 1e6, flush=True)
    if tuple(map(int, vulcan_forward.__version__.split(".")[:2])) < (0, 42):
        exactmix.install()
    p, t0 = build(), time.time()
    if str(r["names"][0]) == "p0" and s is None:  # rows of an unfinished run hold u only
        th = np.asarray(p.theta_batch(jnp.asarray(r["u"][:n])), float)
    mu = depths(p, th, n)
    up = th.copy()
    up[:, p.lnR0_idx] += DLNR0
    np.savez(HERE / "out" / f"{name}.npz", mu=mu, dmu=(depths(p, up, n) - mu) / DLNR0, theta=th, names=np.array(p.names))
    m = (r["iw"][:n] / r["iw"][:n].sum()) @ ((mu if s is None else s["mu"]) - mu) * 1e6
    print(f"{name}: engine minus exact, posterior mean per bin: mean {m.mean():.1f}, {m.min():.1f} to {m.max():.1f} ppm; "
          f"finite rows {np.isfinite(mu).all(1).sum()}/{n}; {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        one(sys.argv[1])
    else:  # the network and the mixing are fixed once per process
        for a in sys.argv[1:]:
            subprocess.run([sys.executable, "-W", "ignore", __file__, a], check=False)
