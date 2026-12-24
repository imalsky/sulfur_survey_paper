"""Draw the reactions that set WASP-39b's SO2, and the reactions missing from the network that would change it most.

Run: python paper_figures/_build/plot_so2_reactions.py. It reads the tables of so2_reaction_gradient.py and
so2_missing_reactions.csv, and writes so2_reaction_ranking.png and so2_missing_reactions.png to paper_figures/, each
with a PDF and a JSON of the plotted values beside this script.
"""

import csv
import json
import re
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

BUILD = Path(__file__).resolve().parent
RATE_FACTOR = 1.1
INK, RED, BLUE, ORANGE = "#2b2b2b", "#CC3311", "#0072B2", "#D55E00"
GUIDE = "#c0c0c0"  # the lines from zero to a point
RANKS_DRAWN = 25  # below a score of about 1e-8 the numbers have no physical meaning
OFFSET = 0.12  # rows, between the two points of one reaction
MODEL = (
    "WASP-39b evening limb, 10x solar, VULCAN 3 with the 2025 S-N-C-H-O network. SO2 is the mean mixing ratio between "
    "0.01 and 10 mbar."
)

# reaction as the network writes it: label, d ln(SO2) / d ln(rate) from a full rerun with the rate 10% higher
RERUN = {
    "OH + S -> H + SO": (r"OH + S $\rightleftharpoons$ SO + H", 0.3390),
    "SO -> S + O": (r"SO + $h\nu$ $\rightarrow$ S + O", -0.2466),
    "H + H + M -> H2 + M": (r"H + H + M $\rightleftharpoons$ H$_2$ + M", -0.2489),
    "SH -> H + S": (r"SH + $h\nu$ $\rightarrow$ S + H", 0.1380),
    "HSO + M -> SO + H + M": (r"HSO + M $\rightleftharpoons$ SO + H + M", -0.1070),
    "SH + O2 -> HSO + O": (r"O + HSO $\rightleftharpoons$ SH + O$_2$", 0.0901),
    "SO + OH -> SO2 + H": (r"SO + OH $\rightleftharpoons$ SO$_2$ + H", 0.0692),
    "SO2 -> SO + O": (r"SO$_2$ + $h\nu$ $\rightarrow$ SO + O", -0.0655),
    "S + SH -> H + S2": (r"S + SH $\rightleftharpoons$ S$_2$ + H", 0.0371),
    "S2 -> S + S": (r"S$_2$ + $h\nu$ $\rightarrow$ S + S", 0.0251),
}
# SO2 change, %, of a full rerun with several missing reactions added at once
TOP_SEVEN_TOGETHER = 11.574
OTHERS_TOGETHER = 0.285  # the 127 below the top seven


def read_table(name: str) -> list[dict]:
    """Read a CSV beside this script."""
    with (BUILD / name).open() as f:
        return list(csv.DictReader(f))


def percent(slope: float) -> float:
    """SO2 change in percent for `RATE_FACTOR` on a rate with this d ln(SO2) / d ln(rate)."""
    return 100 * (RATE_FACTOR**slope - 1)


def formula(reaction: str) -> str:
    """Write a two- or three-body reaction with subscripts and equilibrium arrows."""
    return re.sub(r"(?<=[A-Za-z])(\d)", r"$_\1$", reaction).replace("->", r"$\rightleftharpoons$")


def save(fig: Figure, name: str, note: str, values: dict) -> None:
    """Save the PNG, the PDF and the JSON of the plotted values."""
    fig.savefig(BUILD.parent / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(BUILD / f"{name}.pdf", bbox_inches="tight")
    (BUILD / f"{name}.json").write_text(json.dumps({"what": f"{MODEL} {note}", **values}, indent=1) + "\n")


def draw_ranking() -> None:
    """Draw the gradient and the full rerun of each ranked reaction."""
    gradient = {row["reaction"]: float(row["dln_so2_dln_k"]) for row in read_table("so2_reaction_gradient.csv")}
    ranked = list(gradient)[: len(RERUN)]  # the table is sorted by size
    if set(ranked) != set(RERUN):
        raise ValueError(f"no full rerun of {set(ranked) - set(RERUN)}, now among the {len(RERUN)} largest: run it")
    from_gradient = np.array([percent(gradient[name]) for name in ranked])
    from_rerun = np.array([percent(RERUN[name][1]) for name in ranked])
    row = np.arange(len(ranked), 0, -1)
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    ax.axvline(0, color=INK, lw=0.8)
    for values, shift, marker, colour, label in (
        (from_gradient, OFFSET, "o", INK, "gradient"),
        (from_rerun, -OFFSET, "s", RED, "full rerun"),
    ):
        ax.hlines(row + shift, 0, values, color=GUIDE, lw=0.8, zorder=1)
        ax.plot(values, row + shift, marker, color=colour, ms=5, label=label)
    limit = 1.05 * max(np.abs(from_gradient).max(), np.abs(from_rerun).max())
    ax.set_xlim(-limit, limit)
    ax.set_yticks(row, [RERUN[name][0] for name in ranked], fontsize=10)
    ax.tick_params(axis="y", which="minor", left=False, right=False)
    ax.set_xlabel("SO$_2$ change for a 10% faster reaction (%)")
    ax.legend(loc="lower right")
    note = (
        "'gradient' is d ln(SO2) / d ln(rate) from one reverse-mode solve; 'full_rerun' is the same slope from the "
        "model run again with that rate 10% higher. Forward and reverse rates are scaled together."
    )
    values = {name: {"gradient": gradient[name], "full_rerun": RERUN[name][1]} for name in ranked}
    save(fig, "so2_reaction_ranking", note, {"dln_so2_dln_rate": values})


def draw_scores(ax: Axes, score: dict[str, float]) -> None:
    """Draw the size of the `RANKS_DRAWN` largest scores against their rank."""
    drawn = list(score)[:RANKS_DRAWN]  # the table is sorted by size
    size = np.abs(np.array([score[name] for name in drawn]))
    hso = np.array(["HSO" in name for name in drawn])
    rank = np.arange(1, size.size + 1)
    for chosen, marker, colour, label in (
        (hso, "o", ORANGE, "involves HSO"),
        (np.logical_not(hso), "s", BLUE, "all others"),
    ):
        ax.semilogy(rank[chosen], size[chosen], marker, color=colour, ms=5, label=label)
    ax.set_xlim(0, size.size + 1)
    ax.set_xlabel("rank among 134 missing reactions")
    ax.set_ylabel(r"gradient score, |$\Delta$ ln SO$_2$| to first order")
    ax.legend(loc="upper right")


def draw_missing() -> None:
    """Draw the scores of the missing reactions and the full reruns of the highest ones."""
    rows = read_table("so2_missing_scores.csv")
    score = {row["reaction"]: float(row["dln_so2_to_first_order"]) for row in rows}
    rerun = {
        row["reaction"]: float(row["rerun_so2_change_percent"])
        for row in read_table("so2_missing_reactions.csv")
        if row["rerun_so2_change_percent"]
    }
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.66, 5.2), constrained_layout=True)
    draw_scores(left, score)
    change = np.array([*rerun.values(), OTHERS_TOGETHER])
    row = np.arange(change.size, 0, -1)
    hso = np.array(["HSO" in name for name in rerun] + [False])
    right.hlines(row, 0, change, color=GUIDE, lw=0.8, zorder=1)
    for chosen, marker, colour in ((hso, "o", ORANGE), (np.logical_not(hso), "s", BLUE)):
        right.plot(change[chosen], row[chosen], marker, color=colour, ms=5, clip_on=False)
    right.set_xlim(0, 1.03 * change.max())
    right.set_yticks(row, [*map(formula, rerun), "all below the top 7, together"], fontsize=9)
    right.tick_params(axis="y", which="minor", left=False, right=False)
    right.set_xlabel(r"SO$_2$ change when added and rerun (%)")
    for ax in (left, right):
        ax.set_box_aspect(1)
    note = (
        "The 40 highest-scoring of the 134 two- and three-body reactions that photochem's zahnle_earth network has and "
        "this one lacks, among species it carries; the added rates come from zahnle_earth. 'score' is a gradient: the "
        "change of ln(SO2) to first order if the reaction were added at its real rate. It ranks the reactions and is "
        "not a prediction where it is large. 'full_rerun_percent' is the SO2 change when the reaction is added and the "
        f"model is run again. The figure shows ranks 1 to {RANKS_DRAWN}: smaller scores have no physical meaning."
    )
    values = {
        "score": score,
        "full_rerun_percent": rerun,
        "top_7_together_percent": TOP_SEVEN_TOGETHER,
        "all_below_the_top_7_together_percent": OTHERS_TOGETHER,
    }
    save(fig, "so2_missing_reactions", note, values)


if __name__ == "__main__":
    plt.style.use(BUILD / "science.mplstyle")
    draw_ranking()
    draw_missing()
