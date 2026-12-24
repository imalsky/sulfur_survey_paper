"""Compute d ln(SO2) / d ln(rate) of WASP-39b for every reaction of VULCAN 3, and score reactions it lacks.

Run: python paper_figures/_build/so2_reaction_gradient.py WORK_DIR, with the workspace Python (about 45 minutes on 8
CPUs). The reactions of so2_missing_reactions.csv are added to a copy of the 2025 network, in WORK_DIR, at 1e-12 of
their real rates, so that the column does not change. Beside this script it writes so2_reaction_gradient.csv, the
gradient of each reaction of the network, and so2_missing_scores.csv, the change of ln(SO2) to first order if a
missing reaction were added at its real rate.
"""

import argparse
import csv
import os
import time
from importlib.util import find_spec
from pathlib import Path

import numpy as np

BUILD = Path(__file__).resolve().parent
NETWORK = "thermo/SNCHO_photo_network_2025.txt"
DILUTION = 1e-12  # factor on the rate of an added reaction
N_SOLVES = 1  # the spread between solves is measured in so2_uv_gradient.py: same column, same SO2 measure
FIRST_ADDED_ID = 9001  # the id column of an added row; vulcan3 does not read it
# An added row goes just before the header that follows its block.
TWO_BODY_END, THREE_BODY_END = "# 3-body and Disscoiation Reactions", "# 3-body reactions without high-pressure rates"


def write_extended_network(source: Path, missing: list[dict], target: Path) -> None:
    """Copy the network `source` to `target` with the diluted `missing` reactions at the ends of their blocks."""
    two_body, three_body = [], []
    for i, row in enumerate(missing):
        fields = [f"{DILUTION * float(row['A']):.6e}", row["n"], row["E"]]
        if row["A_inf"]:
            fields += [f"{DILUTION * float(row['A_inf']):.6e}", row["n_inf"], row["E_inf"]]
        block = three_body if row["A_inf"] else two_body
        block.append(f"{FIRST_ADDED_ID + i} [ {row['reaction']} ] {' '.join(fields)} added")
    lines = source.read_text().splitlines()
    second, third = lines.index(TWO_BODY_END), lines.index(THREE_BODY_END)
    parts = [lines[:second], two_body, [""], lines[second:third], three_body, [""], lines[third:]]
    target.write_text("\n".join(line for part in parts for line in part) + "\n")


def write_rows(name: str, header: list[str], rows: list[tuple]) -> None:
    """Write `rows`, (reaction, value, ...), largest value first, beside this script."""
    rows.sort(key=lambda row: -abs(row[1]))
    with (BUILD / name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(header)
        table.writerows([reaction, *(f"{value:.6e}" for value in values)] for reaction, *values in rows)


def main() -> None:
    """Build the extended network, solve once for every reaction and write both tables."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work_dir", type=Path, help="folder for the extended network and JAX's compilation cache")
    work = parser.parse_args().work_dir.resolve()
    with (BUILD / "so2_missing_reactions.csv").open() as f:
        missing = list(csv.DictReader(f))
    source = Path(find_spec("vulcan3").origin).parent / NETWORK
    network = work / "extended_network.txt"
    write_extended_network(source, missing, network)
    thermo_data = work / "NASA9"  # vulcan3 reads it from the network's folder
    if not thermo_data.exists():
        thermo_data.symlink_to(source.parent / "NASA9")
    os.environ["VULCAN3_NETWORK"] = str(network)
    # vulcan3 reads the network when it is first imported.
    from so2_column import converged_column, report_solve  # noqa: PLC0415 (network is set above)
    from vulcan3 import chem_funs  # noqa: PLC0415 (network is set above)
    from vulcan3.steady_state_grad import steady_state_reaction_sensitivity  # noqa: PLC0415 (network is set above)

    names = {row["reaction"] for row in missing}
    found = names & set(chem_funs.NETWORK.Rf.values())
    if len(found) != len(missing):
        raise RuntimeError(f"vulcan3 did not read {names - found} from {network}")
    column = converged_column(work)
    start = time.time()
    result, info = steady_state_reaction_sensitivity(*column.point, **column.settings, n_solves=N_SOLVES)
    report_solve(start, info)
    gradient = np.asarray(result)
    # A forward row i and its reverse i + 1 are scaled together, which keeps the equilibrium.
    pairs = [
        (name, gradient[i] + gradient[i + 1], gradient[i], gradient[i + 1]) for i, name in chem_funs.NETWORK.Rf.items()
    ]
    known = [pair for pair in pairs if pair[0] not in names]
    scores = [(pair[0], pair[1] / DILUTION) for pair in pairs if pair[0] in names]
    write_rows("so2_reaction_gradient.csv", ["reaction", "dln_so2_dln_k", "forward_part", "reverse_part"], known)
    write_rows("so2_missing_scores.csv", ["reaction", "dln_so2_to_first_order"], scores)


if __name__ == "__main__":
    main()
