# @author: SeriouslyAndy(JavaKet)
# @date: 04-12-2026

"""Exercise 1: two Markov models, their log-likelihood matrix, and a genome scanned with it.

Prints, for M1 (+) from S1 and M2 (-) from S2, the dinucleotide counts and the transition
matrix, then LLM = log2(M1 / M2) and the scores of the windows of the target. Saves a chart
(markov_scan.png) with the two transition matrices, the LLM, and the score signal over the
target. With --show the chart opens in a window instead, where the toolbar zooms and pans.

Examples:
    python scan_markov.py
    python scan_markov.py my_genome.fasta --window 20 --threshold 8
    python scan_markov.py ACGCGCGTATATACGCG
    python scan_markov.py --plus CGCGGCGC --minus ATTATAAT
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.colors import Colormap, LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.figure import Figure

from markov import (
    BASES,
    S1,
    S2,
    WINDOW,
    Hit,
    Matrix,
    clean,
    find_hits,
    format_matrix,
    log_likelihood,
    model,
    read_fasta,
    scan,
)

DEFAULT_TARGET = (
    Path(__file__).parent.parent / "lab3" / "GCF_002194405.1_ViralProj390412_genomic.fna"
)
CHART_PATH = Path(__file__).parent / "markov_scan.png"
THRESHOLD = 6.0
MAX_LISTED = 30
SHOWN_HITS = 20

PLUS_COLOUR = "#00a2ff"
MINUS_COLOUR = "#ff6f00"
WHITE = "#ffffff"
BLACK = "#000000"
THRESHOLD_COLOUR = "#ff0000"
CHART_SIZE_IN = (13, 8)


def dna(text: str) -> str:
    """A model sequence argument, which needs at least two bases to make a step."""
    letters = clean(text)
    if len(letters) < 2:
        raise argparse.ArgumentTypeError(f"needs at least two of A, C, G and T: {text!r}")
    return letters


def read_target(source: str) -> tuple[str, str]:
    """(name, DNA) from a FASTA file, or from source itself when it is not a file."""
    path = Path(source)
    if path.is_file():
        with path.open() as file:
            return read_fasta(file, path.name)
    return "Sequence", clean(source)


def draw_heat_map(
    axes: Axes, title: str, matrix: Matrix, colour_map: Colormap, centre: bool
) -> None:
    """A 4 x 4 matrix with its values written in, from bases down and to bases across."""
    values = [value for row in matrix for value in row]
    if centre:
        reach = max(1.0, *(abs(value) for value in values))
        image = axes.imshow(matrix, cmap=colour_map, norm=TwoSlopeNorm(0, -reach, reach))
    else:
        image = axes.imshow(matrix, cmap=colour_map, vmin=0, vmax=1)
    for i, row in enumerate(matrix):
        for j, value in enumerate(row):
            axes.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=8, color=BLACK)
    axes.set_xticks(range(len(BASES)), list(BASES))
    axes.set_yticks(range(len(BASES)), list(BASES))
    axes.set_xlabel("to")
    axes.set_ylabel("from")
    axes.set_title(title, fontsize=10)
    axes.figure.colorbar(image, ax=axes, shrink=0.8)


def draw_scan(
    name: str,
    target: str,
    matrices: list[tuple[str, Matrix]],
    scores: list[float],
    hits: list[Hit],
    window: int,
    threshold: float,
) -> Figure:
    """The three matrices on top and the window scores of the target below."""
    figure = plt.figure(figsize=CHART_SIZE_IN)
    grid = figure.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.45)
    for column, (title, matrix) in enumerate(matrices):
        is_llm = column == len(matrices) - 1
        if is_llm:
            colour_map = LinearSegmentedColormap.from_list(
                "llm", [MINUS_COLOUR, WHITE, PLUS_COLOUR]
            )
        else:
            colour_map = LinearSegmentedColormap.from_list("tr", [WHITE, PLUS_COLOUR])
        draw_heat_map(figure.add_subplot(grid[0, column]), title, matrix, colour_map, is_llm)

    signal = figure.add_subplot(grid[1, :])
    positions = range(1, len(scores) + 1)
    signal.plot(positions, scores, color=BLACK, linewidth=0.6)
    signal.fill_between(
        positions, scores, 0, where=[s > 0 for s in scores], color=PLUS_COLOUR, alpha=0.4
    )
    signal.fill_between(
        positions, scores, 0, where=[s < 0 for s in scores], color=MINUS_COLOUR, alpha=0.4
    )
    signal.axhline(
        threshold, color=THRESHOLD_COLOUR, linestyle="--", linewidth=1, label="threshold"
    )
    for hit in hits:
        signal.axvspan(hit.first - 0.5, hit.last + window - 0.5, color=PLUS_COLOUR, alpha=0.15)
    signal.axhline(0, color=BLACK, linewidth=0.5)
    signal.set_xlabel("Window start (nt)")
    signal.set_ylabel("Score (bits)")
    signal.set_title(
        f"{name}: {len(target):,} nt, window {window}, {len(hits)} {'run' if len(hits) == 1 else 'runs'} at or above "
        f"{threshold:g}. Above 0 looks like M1 (+), below like M2 (-)",
        fontsize=10,
    )
    signal.legend(loc="upper right")
    return figure


def main() -> None:
    parser = argparse.ArgumentParser(description="Markov chain log-likelihood scanner")
    parser.add_argument("target", nargs="?", default=str(DEFAULT_TARGET), help="FASTA file or DNA")
    parser.add_argument("--plus", type=dna, default=S1, help="sequence of the M1 (+) model")
    parser.add_argument("--minus", type=dna, default=S2, help="sequence of the M2 (-) model")
    parser.add_argument("-w", "--window", type=int, default=WINDOW)
    parser.add_argument("-t", "--threshold", type=float, default=THRESHOLD)
    parser.add_argument("--show", action="store_true", help="open the chart instead of saving it")
    args = parser.parse_args()
    if args.window < 2:
        parser.error("the window needs at least 2 bases")
    name, target = read_target(args.target)
    if not target:
        parser.error(f"no DNA in {args.target}")

    plus, minus = model(args.plus), model(args.minus)
    llm = log_likelihood(plus, minus)
    for label, chain in [("M1 (+)", plus), ("M2 (-)", minus)]:
        counts = "  ".join(f"{base} {count}" for base, count in zip(BASES, chain.nucleotides))
        print(f"{label} = {chain.sequence} ({len(chain.sequence)} nt)   {counts}")
        print("\n".join(format_matrix("Dinucleotide counts", chain.pairs, "8d")))
        print()
        title = "Transition probabilities Tr = count(XY) / count(X)"
        print("\n".join(format_matrix(title, chain.transitions, "8.3f")))
        print()
    print("\n".join(format_matrix("Log-likelihood matrix LLM = log2(M1 / M2)", llm, "8.3f")))
    print()

    scores = scan(target, llm, args.window)
    hits = find_hits(scores, args.threshold)
    counts = "  ".join(f"{base} {target.count(base)}" for base in BASES)
    print(f"Target: {name} ({len(target)} nt)   {counts}")
    print(f"Window: {args.window}   Windows scanned: {len(scores)}")
    print()

    order = list(range(len(scores)))
    if len(scores) > MAX_LISTED:
        order = sorted(order, key=lambda i: -scores[i])[:MAX_LISTED]
        print("Top windows")
    else:
        print("Windows")
    print(f"{'Start':>6}  {'Window':<{args.window}}  {'Score':>8}")
    for i in order:
        print(f"{i + 1:6d}  {target[i : i + args.window]}  {scores[i]:8.3f}")
    print()

    print(f"Runs at or above {args.threshold:g}: {len(hits)}")
    for hit in hits[:SHOWN_HITS]:
        stop = hit.last + args.window - 1
        print(f"  {hit.first}-{stop}  best window at {hit.best}  {hit.score:.3f}")
    if len(hits) > SHOWN_HITS:
        print(f"  ... and {len(hits) - SHOWN_HITS} more")

    matrices = [("Tr of M1 (+)", plus.transitions), ("Tr of M2 (-)", minus.transitions)]
    matrices.append(("LLM = log2(M1 / M2)", llm))
    figure = draw_scan(name, target, matrices, scores, hits, args.window, args.threshold)
    if args.show:
        plt.show()
    else:
        figure.savefig(CHART_PATH, dpi=150, bbox_inches="tight")
        print()
        print(f"Chart saved to {CHART_PATH.name}")


if __name__ == "__main__":
    main()
