"""Is the differential grid swap contaminated by the unrepaired-mps1 term? Window metrics of: mps1 alone (leak),
differential stagger/kurucz/mps2, absolute stagger/kurucz/mps2 (Eureka!'s own, unrepaired)."""
import numpy as np

import rb
import summarize_lib as SL

for t in ["HAT-P-12b_SOSS", "WASP-39b_SOSS", "WASP-166b_SOSS", "WASP-96b_SOSS", "TOI-1130b_SOSS", "WASP-107b_SOSS"]:
    for o in (["order1"] if t.startswith("WASP-166") else ["order1", "order2"]):
        v = rb.load(t, o)
        la = np.load(f"{rb.OUT}/ldalt_{t}_{o}.npz")
        n = len(v["flux"])
        base = rb.arrays(rb.fit_all(v), n)
        e = 2 * v["rp_prod"] * 0.5 * (v["rp_elo"] + v["rp_ehi"]) * 1e6
        win = SL.window_mask(t, o, v["wave"]) if o == "order1" else np.ones(n, bool)
        out = []
        for lab, arr in [("mps1_abs", la["mps1"]), ("stag_diff", v["ld"] + la["stagger"] - la["mps1"]), ("stag_abs", la["stagger"]),
                         ("kur_diff", v["ld"] + la["kurucz"] - la["mps1"]), ("kur_abs", la["kurucz"]),
                         ("mps2_diff", v["ld"] + la["mps2"] - la["mps1"]), ("mps2_abs", la["mps2"])]:
            r = rb.arrays(rb.fit_all(v, ld_arr=arr), n)
            d = (r["depth"] - base["depth"]) * 1e6
            m = SL.sf(v["wave"][win], d[win], e[win])
            out.append(f"{lab}: S={m['S']:.2f} F={m['F']:.2f} sl={m['slope']:+.0f} rms={m['resid_rms']:.2f}")
        print(t, o, "mean|u_prod-mps1_abs|", np.abs(v["ld"] - la["mps1"]).mean(0).round(4))
        print("   ", " | ".join(out), flush=True)
