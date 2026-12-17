# @author: SeriouslyAndy(JavaKet)
# @date: 20-11-2026

"""Exercise 1: align two DNA sequences with Needleman-Wunsch and show the score matrix.

Prints the score matrix F with the traceback path marked, the alignment and its numbers, and
saves the matrix as a heat map with the path drawn on it (alignment.png).

Examples:
    python align.py
    python align.py GAATTCAGTTA GGATCGA
    python align.py GAATTCAGTTA GGATCGA --match 2 --mismatch -1 --gap -2
    python align.py --show
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from needleman_wunsch import (
    GAP,
    MATCH,
    MISMATCH,
    S1,
    S2,
    Alignment,
    align,
    format_alignment,
    format_matrix,
)

CHART_PATH = Path(__file__).parent / "alignment.png"
NEGATIVE_COLOUR = "#00a2ff"
ZERO_COLOUR = "#ffffff"
POSITIVE_COLOUR = "#ff0000"
PATH_COLOUR = "#000000"
MAX_LABELLED = 30
CELL_IN = 0.4
MIN_CHART_IN = 6
MAX_CHART_IN = 14


def dna(text: str) -> str:
    """An argument as upper case letters, so that "acgt" and "ACGT" align the same."""
    letters = "".join(text.split()).upper()
    if not letters.isalpha():
        raise argparse.ArgumentTypeError(f"not a sequence of letters: {text!r}")
    return letters


def draw_matrix(alignment: Alignment) -> Figure:
    """F as a heat map, 0 in white, with the optimal path outlined cell by cell."""
    rows, columns = len(alignment.a) + 1, len(alignment.b) + 1
    size = min(MAX_CHART_IN, max(MIN_CHART_IN, CELL_IN * max(rows, columns)))
    figure, axes = plt.subplots(figsize=(size, size))
    values = [value for row in alignment.scores for value in row]
    reach = max(1, -min(values), max(values))
    colours = LinearSegmentedColormap.from_list(
        "scores", [NEGATIVE_COLOUR, ZERO_COLOUR, POSITIVE_COLOUR]
    )
    image = axes.imshow(
        alignment.scores, cmap=colours, norm=TwoSlopeNorm(0, vmin=-reach, vmax=reach)
    )
    figure.colorbar(image, ax=axes, label="F(i, j)", shrink=0.8)

    for i, j in alignment.path:
        axes.add_patch(
            Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor=PATH_COLOUR, linewidth=1.5)
        )
    if max(rows, columns) <= MAX_LABELLED:
        for i, row in enumerate(alignment.scores):
            for j, value in enumerate(row):
                axes.text(j, i, str(value), ha="center", va="center", fontsize=7, color=PATH_COLOUR)

    axes.set_xticks(range(columns), ["-", *alignment.b])
    axes.set_yticks(range(rows), ["-", *alignment.a])
    axes.xaxis.tick_top()
    axes.set_xlabel("S2")
    axes.set_ylabel("S1")
    axes.set_title(
        f"Needleman-Wunsch, match {alignment.match:+d}, mismatch {alignment.mismatch:+d}, "
        f"gap {alignment.gap:+d}, score {alignment.score}",
        pad=24,
    )
    figure.tight_layout()
    return figure


def main() -> None:
    parser = argparse.ArgumentParser(description="Needleman-Wunsch global alignment")
    parser.add_argument("s1", nargs="?", type=dna, default=S1)
    parser.add_argument("s2", nargs="?", type=dna, default=S2)
    parser.add_argument("--match", type=int, default=MATCH)
    parser.add_argument("--mismatch", type=int, default=MISMATCH)
    parser.add_argument("--gap", type=int, default=GAP)
    parser.add_argument("--show", action="store_true", help="open the chart instead of saving it")
    args = parser.parse_args()

    alignment = align(args.s1, args.s2, args.match, args.mismatch, args.gap)
    print(f"S1 = {alignment.a} ({len(alignment.a)} nt)")
    print(f"S2 = {alignment.b} ({len(alignment.b)} nt)")
    print(
        f"Scoring: match {alignment.match:+d}, mismatch {alignment.mismatch:+d}, "
        f"gap {alignment.gap:+d}"
    )
    print()
    print("Score matrix F (* = traceback path)")
    print("\n".join(format_matrix(alignment)))
    print()
    print("Alignment")
    print("\n".join(format_alignment(alignment)))

    figure = draw_matrix(alignment)
    if args.show:
        plt.show()
    else:
        figure.savefig(CHART_PATH, dpi=150)
        print()
        print(f"Chart saved to {CHART_PATH.name}")


if __name__ == "__main__":
    main()
