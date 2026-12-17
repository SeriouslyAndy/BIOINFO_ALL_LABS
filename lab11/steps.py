#!/usr/bin/env python3

"""Lab 11 - where a machine is after each step.

A machine that starts in A has the state vector (1 0 0 ...). Each step multiplies the vector by
the machine's matrix. The script prints the steps and plots the chance of being in each state, in
percent, as one trend line per state: six steps of the ABCD machine (problem 1) and eleven of
problem 2's chain.

Example:
    python steps.py         # prints the steps and writes graphs/steps_*.png
"""

import math
from fractions import Fraction
from pathlib import Path

from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

from markov import ABCD, CHAIN_2, GRAPHS, Machine

STEPS = 6
STEPS_2 = 11  # problem 2's chart: steps 1 to 11
START = "A"
LABELLED_LINES = 4  # with more lines than this, only the highest one is labelled

Vector = tuple[Fraction, ...]

# One colour and one marker per state, always in this order. The colours are the first five
# slots of the dataviz palette, checked for colour blindness; the markers tell them apart in print.
COLOURS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4")
MARKERS = ("o", "s", "^", "D", "v")
SURFACE = "#ffffff"
TEXT = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e4e3df"


def step(vector: Vector, matrix: tuple[Vector, ...]) -> Vector:
    """One step of the machine: the row vector times the matrix."""
    columns = zip(*matrix)
    return tuple(sum((p * q for p, q in zip(vector, column)), Fraction(0)) for column in columns)


def walk(graph: Machine, start: str, steps: int) -> list[Vector]:
    """The state vector after each of the first `steps` steps, starting in state `start`."""
    vector = tuple(Fraction(state == start) for state in graph.states)
    vectors = []
    for _ in range(steps):
        vector = step(vector, graph.matrix)
        vectors.append(vector)
    return vectors


def print_steps(graph: Machine, vectors: list[Vector]) -> None:
    """Prints one line per step, with the chance of being in each state."""
    print(f"{graph.title}, starting in {START}\n")
    print("Step  " + "".join(f"{state:>9}" for state in graph.states))
    for number, vector in enumerate(vectors, start=1):
        print(f"{number:>4}  " + "".join(f"{float(p):>9.4f}" for p in vector))
    print()


def style(axes: Axes, steps: list[int], top: float) -> None:
    """Quiet axes: a percent scale from 0, one tick per step and light horizontal grid lines."""
    axes.set_facecolor(SURFACE)
    axes.set_xticks(steps)
    axes.set_xlim(1 - 0.05 * len(steps), steps[-1] + 0.15 * len(steps))
    axes.set_ylim(0, top)
    axes.yaxis.set_major_formatter(PercentFormatter(decimals=0))
    axes.set_xlabel("Step", color=MUTED)
    axes.set_ylabel("Chance of being in the state", color=MUTED)
    axes.grid(axis="y", color=GRID, linewidth=0.8)
    axes.set_axisbelow(True)
    axes.tick_params(colors=MUTED, length=0)
    for side in ("top", "right", "left"):
        axes.spines[side].set_visible(False)
    axes.spines["bottom"].set_color(GRID)


def trend(axes: Axes, state: str, index: int, percents: list[float], labelled: bool) -> None:
    """One state's line, with the state and its last value written after it when `labelled`."""
    steps = list(range(1, len(percents) + 1))
    axes.plot(
        steps,
        percents,
        color=COLOURS[index],
        marker=MARKERS[index],
        linewidth=1.6,
        markersize=7,
        markeredgecolor=SURFACE,
        markeredgewidth=1.5,
        label=state,
    )
    if labelled:
        label = f"{state}  {percents[-1]:.1f}%"
        axes.annotate(
            label,
            (steps[-1], percents[-1]),
            xytext=(10, 0),
            textcoords="offset points",
            va="center",
        )


def plot(graph: Machine, vectors: list[Vector]) -> Path:
    """Draws one trend line per state, in percent, to graphs/steps_<name>.png."""
    steps = list(range(1, len(vectors) + 1))
    lines = [[float(vector[index]) * 100 for vector in vectors] for index in range(len(vectors[0]))]
    highest = max(range(len(lines)), key=lambda index: lines[index][-1])
    figure = Figure(figsize=(8, 5), dpi=150, facecolor=SURFACE)
    axes = figure.subplots()
    style(axes, steps, min(100, math.ceil(max(map(max, lines)) / 10) * 10 + 10))
    for index, (state, percents) in enumerate(zip(graph.states, lines)):
        trend(axes, state, index, percents, len(lines) <= LABELLED_LINES or index == highest)
    axes.set_title(f"{graph.title}, starting in {START}", loc="left", color=TEXT, pad=28)
    legend_place = {"loc": "lower left", "bbox_to_anchor": (0, 1.0), "ncol": len(graph.states)}
    axes.legend(**legend_place, frameon=False, labelcolor=MUTED)
    figure.tight_layout()
    path = GRAPHS / f"steps_{graph.name}.png"
    figure.savefig(path, facecolor=SURFACE)
    return path


def main() -> None:
    """Prints the steps of both machines and plots their trends."""
    GRAPHS.mkdir(exist_ok=True)
    for graph, steps in ((ABCD, STEPS), (CHAIN_2, STEPS_2)):
        vectors = walk(graph, START, steps)
        print_steps(graph, vectors)
        print(f"Wrote {plot(graph, vectors)}\n")


if __name__ == "__main__":
    main()
