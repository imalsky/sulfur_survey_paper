"""Alternative limb-darkening coefficients on each visit's sci bin edges, from ld_coeffs.coefficients (Eureka!'s own
Stage 4 function, no ld_repairs). Writes ld_<target>.npz. No network (socket blocked)."""
import socket, sys, numpy as np, traceback
def _no(*a, **k): raise RuntimeError("network blocked")
socket.socket.connect = _no
import rob
import ld_coeffs as L
VAR = ["mps1_tri", "mps1", "mps2_tri", "kurucz_tri", "stagger"]
for T in sys.argv[1:]:
    d = rob.load_visit(T); c = d["cfg"]
    mode = c["mode"]; star = (c["teff"], c["logg"], c["feh"])
    edges = np.append(d["lo"], d["hi"][-1]); assert np.allclose(d["lo"][1:], d["hi"][:-1], atol=1e-5), "non contiguous"
    out = {"edges": edges, "star": np.array(star)}
    for v in VAR:
        for ddir in (L.OUT / "exotic_ld_data_extra", rob.PAPER / "data/reduction_reference_files/exotic_ld_data"):
            L.LD_DATA = ddir; L._sld.cache_clear()
            try:
                out[v] = L.coefficients(star, mode, edges, v)
                print(T, v, "ok", ddir.name, out[v][-1].round(4), "prod white", d["ldw"].round(4), flush=True)
                break
            except Exception as e:
                print(T, v, "FAILED in", ddir.name, repr(e)[:150], flush=True)
    np.savez(f"ld_{T}.npz", **out)
