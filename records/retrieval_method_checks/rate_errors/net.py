"""The network's reactions as pairs, with the row numbers of each, for reading grad.py's output."""

import numpy as np
from vulcan3 import network as net_mod
from vulcan3.paths import resolve_data_path


def reactions():
    """List (label, rows, is_photolysis): a reaction and its reverse move together, at a fixed equilibrium constant."""
    n = net_mod.parse_network(str(resolve_data_path("thermo/SNCHO_photo_network_2025.txt")))
    photo = np.asarray(n.is_photo, bool)
    got = []
    for f in range(1, n.nr + 1, 2):
        if f not in n.Rf:
            continue
        if photo[f]:
            got.append((str(n.Rf[f]), [f], True))
        else:
            got.append((str(n.Rf[f]), [f, f + 1] if f < n.stop_rev_indx else [f], False))
    return n, got
