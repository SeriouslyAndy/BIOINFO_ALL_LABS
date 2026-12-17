# @author: SeriouslyAndy(JavaKet)
# @date: 27-11-2026

"""Exercise 1: build a PWM from example motifs and scan a genome with a sliding window.

Prints the count, relative frequency and log-likelihood matrices, the base frequencies of the
target, the best windows and the hits above the threshold. Saves a chart (motif_scan.png) with
the score signal over the DNA track, and the motif logo next to the target's background. With
--show the chart opens in a window instead, where the toolbar zooms and pans.

Examples:
    python scan_motifs.py
    python scan_motifs.py my_genome.fasta --threshold 6
    python scan_motifs.py ACGTCAGGTAAGTACGT
    python scan_motifs.py --motifs GGTAAG GGTGAG AGTAAG
    python scan_motifs.py --random --show
"""

import argparse
import random
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure

from pwm import (
    BACKGROUND,
    BASES,
    MOTIFS,
    Hit,
    Pwm,
    base_counts,
    build,
    clean,
    find_hits,
    format_matrix,
    read_fasta,
    scan,
)

DEFAULT_TARGET = (
    Path(__file__).parent.parent / "lab3" / "GCF_002194405.1_ViralProj390412_genomic.fna"
)
CHART_PATH = Path(__file__).parent / "motif_scan.png"
THRESHOLD = 4.0
RANDOM_MOTIFS = 10
RANDOM_WIDTH = 10
TOP_WINDOWS = 20
SHOWN_HITS = 20

BASE_COLOURS = ["#5eff00", "#00a2ff", "#ffae00", "#ff6f00"]
SIGNAL_COLOUR = "#ff0000"
HIT_COLOUR = "#ff64b9"
MAX_LETTERS = 300
CHART_SIZE_IN = (13, 8)


def read_target(source: str) -> tuple[str, str]:
    """(name, DNA) from a FASTA file, or from source itself when it is not a file."""
    path = Path(source)
    if path.is_file():
        with path.open() as file:
            return read_fasta(file, path.name)
    return "Sequence", clean(source)


def random_motifs(rng: random.Random) -> list[str]:
    return ["".join(rng.choices(BASES, k=RANDOM_WIDTH)) for _ in range(RANDOM_MOTIFS)]


def draw_track(axes: Axes, dna: str) -> None:
    """The DNA as one coloured cell per base, position 1 at x = 1."""
    colours = ListedColormap(BASE_COLOURS)
    axes.imshow(
        [[BASES.index(base) for base in dna]],
        cmap=colours,
        vmin=0,
        vmax=len(BASES) - 1,
        aspect="auto",
        interpolation="nearest",
        extent=(0.5, len(dna) + 0.5, 0, 1),
    )
    if len(dna) <= MAX_LETTERS:
        for position, base in enumerate(dna, start=1):
            axes.text(position, 0.5, base, ha="center", va="center", fontsize=7, color="#000000")
    axes.set_yticks([])
    axes.set_xlabel("Position (nt)")


def draw_logo(axes: Axes, title: str, columns: list[list[float]]) -> None:
    """Stacked bars, one per column, each split into the shares of A, C, G and T."""
    bottoms = [0.0] * len(columns)
    for k, (base, colour) in enumerate(zip(BASES, BASE_COLOURS)):
        heights = [column[k] for column in columns]
        axes.bar(range(1, len(columns) + 1), heights, bottom=bottoms, color=colour, label=base)
        bottoms = [bottom + height for bottom, height in zip(bottoms, heights)]
    axes.set_title(title, fontsize=10)
    axes.set_ylim(0, 1)
    axes.set_xticks(range(1, len(columns) + 1))


def draw_scan(
    name: str, dna: str, pwm: Pwm, scores: list[float], hits: list[Hit], threshold: float
) -> Figure:
    """The signal over the DNA track on top, the motif logo and the background below."""
    figure = plt.figure(figsize=CHART_SIZE_IN)
    grid = figure.add_gridspec(3, 4, height_ratios=[4, 0.5, 2.5], hspace=0.5)
    signal = figure.add_subplot(grid[0, :])
    track = figure.add_subplot(grid[1, :], sharex=signal)

    signal.plot(range(1, len(scores) + 1), scores, color=SIGNAL_COLOUR, linewidth=0.7)
    signal.axhline(threshold, color=HIT_COLOUR, linestyle="--", linewidth=1, label="threshold")
    for hit in hits:
        signal.axvspan(hit.first - 0.5, hit.last + pwm.width - 0.5, color=HIT_COLOUR, alpha=0.25)
    top = max([*scores, threshold, 1.0]) * 1.05
    signal.set_ylim(max(min(scores, default=0.0), -top), top)
    signal.set_ylabel("Window score")
    signal.set_title(
        f"{name}: {len(dna):,} nt, N = {len(pwm.motifs)}, W = {pwm.width}, "
        f"{len(hits)} {'hit' if len(hits) == 1 else 'hits'} at or above {threshold:g}",
        fontsize=10,
    )
    signal.legend(loc="upper right")
    signal.tick_params(labelbottom=False)
    draw_track(track, dna)

    columns = [[pwm.frequencies[k][j] for k in range(len(BASES))] for j in range(pwm.width)]
    draw_logo(figure.add_subplot(grid[2, :3]), "Motif set: base share per position", columns)
    counts = base_counts(dna)
    background = figure.add_subplot(grid[2, 3])
    draw_logo(background, "Target background", [[count / max(len(dna), 1) for count in counts]])
    background.set_xticks([])
    background.legend(loc="upper left", bbox_to_anchor=(1, 1))
    return figure


def main() -> None:
    parser = argparse.ArgumentParser(description="PWM motif scanner")
    parser.add_argument("target", nargs="?", default=str(DEFAULT_TARGET), help="FASTA file or DNA")
    parser.add_argument("-m", "--motifs", nargs="+", metavar="MOTIF", help="example motifs")
    parser.add_argument("--random", action="store_true", help="use random motifs instead")
    parser.add_argument("-t", "--threshold", type=float, default=THRESHOLD)
    parser.add_argument("--show", action="store_true", help="open the chart instead of saving it")
    args = parser.parse_args()

    if args.random:
        motifs = random_motifs(random.Random())
    else:
        motifs = [motif.upper() for motif in args.motifs or MOTIFS]
    try:
        pwm = build(motifs)
    except ValueError as error:
        parser.error(str(error))
    name, dna = read_target(args.target)
    if not dna:
        parser.error(f"no DNA in {args.target}")

    print(f"Motifs: N = {len(motifs)}, W = {pwm.width}")
    for number, motif in enumerate(motifs, start=1):
        print(f"{number:3d}  {motif}")
    print()
    for title, rows, spec in [
        ("Count matrix", pwm.counts, "8.6g"),
        ("Relative frequency matrix", pwm.frequencies, "8.3g"),
        (f"Log-likelihood matrix ln(freq / {BACKGROUND})", pwm.scores, "8.3f"),
    ]:
        print("\n".join(format_matrix(title, pwm, rows, spec)))
        print()

    scores = scan(dna, pwm)
    hits = find_hits(scores, args.threshold)
    print(f"Target: {name} ({len(dna)} nt)")
    for base, count in zip(BASES, base_counts(dna)):
        print(f"  {base}  {count:6d}  {count / max(len(dna), 1) * 100:6.2f}%")
    print(f"Windows scanned: {len(scores)}")
    print()

    print("Top windows")
    print(f"{'Start':>6}  {'Window':<{pwm.width}}  {'Score':>8}")
    best = sorted(range(len(scores)), key=lambda i: -scores[i])[:TOP_WINDOWS]
    for i in best:
        print(f"{i + 1:6d}  {dna[i : i + pwm.width]}  {scores[i]:8.3f}")
    print()

    print(f"Hits at or above {args.threshold:g}: {len(hits)}")
    for hit in hits[:SHOWN_HITS]:
        print(
            f"  {hit.first}-{hit.last + pwm.width - 1}  best window at {hit.best}  {hit.score:.3f}"
        )
    if len(hits) > SHOWN_HITS:
        print(f"  ... and {len(hits) - SHOWN_HITS} more")

    figure = draw_scan(name, dna, pwm, scores, hits, args.threshold)
    if args.show:
        plt.show()
    else:
        figure.savefig(CHART_PATH, dpi=150, bbox_inches="tight")
        print()
        print(f"Chart saved to {CHART_PATH.name}")


if __name__ == "__main__":
    main()
