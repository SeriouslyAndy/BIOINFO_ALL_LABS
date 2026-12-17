#!/usr/bin/env python3

"""Lab 11 - Markov chains and stochastic machines.

Counts which letter follows which in a DNA sequence, turns the counts into transition
probabilities and draws the chain as a graph. It also draws the small machines from lab11.md and
says whether each one is stochastic.

Needs Graphviz (the `dot` program) to draw the graphs.

Example:
    python markov.py        # prints the matrices and writes graphs/*.png
"""

import subprocess
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

SEQUENCE = "ATTCGAATCCATTAG"
BASES = "ATGC"  # the row and column order used in lab11.md
SEQUENCE_2 = "ATGCTATGGABBBBB"  # problem 2
STATES_2 = "ATCGB"  # problem 2 writes its rows and columns in this order
GRAPHS = Path(__file__).parent / "graphs"

Matrix = tuple[tuple[Fraction, ...], ...]

GRAPH_STYLE = 'fontname="Helvetica" fontsize=13 pad=0.4 nodesep=1.2 ranksep=1.1 labelloc=b'
NODE_STYLE = (
    'shape=circle fixedsize=true width=0.7 style=filled fillcolor="#dbe7fb" color="#2457c5"'
    ' penwidth=1.6 fontname="Helvetica-Bold" fontsize=18'
)
EDGE_STYLE = 'color="#4a4a4a" fontname="Helvetica" fontsize=13 arrowsize=0.8 penwidth=1.3'
TABLE_STYLE = 'border="0" cellborder="1" cellspacing="0" cellpadding="5" color="#b0b0b0"'


@dataclass(frozen=True)
class Machine:
    """A state machine: one row of transition probabilities per state, and how to lay it out.

    `ranks` lists the states that sit side by side, top row first ("AB", "C" puts C under A and
    B, as in the ABC sketch). With no ranks, Graphviz places the states itself.
    """

    name: str
    title: str
    states: str
    matrix: Matrix
    direction: str = "LR"
    ranks: tuple[str, ...] = ()


def machine(title: str, states: str, *rows: str, ranks: tuple[str, ...] = ()) -> Machine:
    """Builds a machine from rows written as in the notes ("0.5 0.5", "1/3 1/3 1/3")."""
    matrix = tuple(tuple(Fraction(cell) for cell in row.split()) for row in rows)
    direction = "TB" if ranks else "LR"
    return Machine(f"machine_{title}", f"Machine {title}", states, matrix, direction, ranks)


# The matrix V of lab11.md.
ABCD = machine(
    "ABCD",
    "ABCD",
    "0.6 0.2 0.2 0",
    "0 0.2 0.8 0",
    "0.5 0 0 0.5",
    "0.5 0.5 0 0",
    ranks=("AB", "CD"),
)

# The machines and matrices in lab11.md. The ABC sketch has no numbers, so each of its states
# splits evenly over its arrows.
MACHINES = (
    machine("1", "AB", "0 1", "0 0"),
    machine("2", "AB", "0 1", "1 0"),
    machine("3", "AB", "0 1", "0.5 0.5"),
    machine("4", "AB", "0.5 0.5", "0.5 0.5"),
    machine("ABC", "ABC", "0.5 0.5 0", "0 0 1", "0.5 0.5 0", ranks=("AB", "C")),
    ABCD,
)


def count_transitions(sequence: str, states: str) -> tuple[tuple[int, ...], ...]:
    """Counts how often each letter follows each letter ("AT" adds one to row A, column T)."""
    counts = [[0] * len(states) for _ in states]
    for current, following in zip(sequence, sequence[1:]):
        counts[states.index(current)][states.index(following)] += 1
    return tuple(tuple(row) for row in counts)


def to_probabilities(counts: tuple[tuple[int, ...], ...]) -> Matrix:
    """Divides each row by its total. A row with no counts stays all zero."""
    return tuple(tuple(Fraction(cell, sum(row) or 1) for cell in row) for row in counts)


def check(states: str, matrix: Matrix) -> tuple[bool, str]:
    """Says whether a machine is stochastic, and why.

    Every row has to add up to 1, and at least one state has to pick its next state at random.
    A machine whose arrows all have probability 1 always does the same thing, so it is not
    stochastic.
    """
    for state, row in zip(states, matrix):
        total = sum(row, Fraction(0))
        if total != 1:
            return False, f"Row {state} adds up to {show(total)}, not 1."
    if all(cell in (0, 1) for row in matrix for cell in row):
        return False, "Every arrow has probability 1, so nothing is left to chance."
    return True, "Every row adds up to 1 and the next state is picked at random."


def verdict(states: str, matrix: Matrix) -> tuple[str, str]:
    """The answer to "Is this a stochastic machine?" as in the notes ("yes"), and the reason."""
    stochastic, reason = check(states, matrix)
    return ("yes" if stochastic else "no"), reason


def show(probability: Fraction) -> str:
    """Writes a probability the way the notes do: "1", "0.5", "0.33"."""
    return f"{float(probability):.2f}".rstrip("0").rstrip(".")


def shown(matrix: Matrix) -> list[list[str]]:
    """The cells of a probability matrix, written as in the notes."""
    return [[show(cell) for cell in row] for row in matrix]


def table(states: str, cells: list[list[str]]) -> str:
    """A matrix as a Graphviz HTML-like table, with the states as row and column headings."""
    head = "<tr><td></td>" + "".join(f"<td><b>{state}</b></td>" for state in states) + "</tr>"
    body = "".join(
        f"<tr><td><b>{state}</b></td>" + "".join(f"<td>{cell}</td>" for cell in row) + "</tr>"
        for state, row in zip(states, cells)
    )
    return f"<table {TABLE_STYLE}>{head}{body}</table>"


def caption(graph: Machine, tables: list[tuple[str, str]]) -> str:
    """The text under a graph: a title, the matrices side by side and the verdict."""
    answer, reason = verdict(graph.states, graph.matrix)
    span = len(tables)
    headings = "".join(f"<td><i>{heading}</i></td>" for heading, _ in tables)
    bodies = "".join(f"<td>{body}</td>" for _, body in tables)
    return (
        f'<table border="0" cellspacing="6"><tr><td colspan="{span}"><b>{graph.title}</b></td>'
        f"</tr><tr>{headings}</tr><tr>{bodies}</tr>"
        f'<tr><td colspan="{span}"><b>Is this a stochastic machine? {answer}</b><br/>{reason}'
        "</td></tr></table>"
    )


def arrow(graph: Machine, source: str, target: str, probability: Fraction) -> str:
    """One arrow of the graph. A loop on a top row state goes above it, where there is room."""
    top_loop = source == target and bool(graph.ranks) and source in graph.ranks[0]
    ends = f"{source}:nw -> {target}:ne" if top_loop else f"{source} -> {target}"
    return f'  {ends} [label=" {show(probability)} "];'


def to_dot(graph: Machine, tables: list[tuple[str, str]]) -> str:
    """Writes a machine as a Graphviz graph: one circle per state, one arrow per non-zero cell."""
    ranks = [f"  {{rank=same; {'; '.join(rank)};}}" for rank in graph.ranks]
    arrows = [
        arrow(graph, source, target, cell)
        for source, row in zip(graph.states, graph.matrix)
        for target, cell in zip(graph.states, row)
        if cell
    ]
    return "\n".join(
        [
            "digraph {",
            f"  graph [rankdir={graph.direction} {GRAPH_STYLE}];",
            f"  graph [label=<{caption(graph, tables)}>];",
            f"  node [{NODE_STYLE}];",
            f"  edge [{EDGE_STYLE}];",
            *(f"  {state};" for state in graph.states),
            *ranks,
            *arrows,
            "}",
        ]
    )


def draw(graph: Machine, tables: list[tuple[str, str]]) -> Path:
    """Draws a machine to graphs/<name>.png with Graphviz and returns the path."""
    path = GRAPHS / f"{graph.name}.png"
    command = ["dot", "-Tpng", "-Gdpi=150", "-o", str(path)]
    subprocess.run(command, input=to_dot(graph, tables), text=True, check=True)
    return path


def print_matrix(title: str, states: str, cells: list[list[str]]) -> None:
    """Prints a matrix with the states as row and column headings."""
    print(title)
    print("     " + "".join(f"{state:>6}" for state in states))
    for state, row in zip(states, cells):
        print(f"  {state}  " + "".join(f"{cell:>6}" for cell in row))
    print()


def report(graph: Machine, tables: list[tuple[str, str]]) -> None:
    """Prints the verdict for a machine and draws its graph."""
    answer, reason = verdict(graph.states, graph.matrix)
    print(f"Is this a stochastic machine? {answer}. {reason}")
    print(f"Wrote {draw(graph, tables)}\n")


def sequence_machine(name: str, sequence: str, states: str, ranks: tuple[str, ...] = ()) -> Machine:
    """The chain of a sequence: its states, with the transition probabilities as arrows."""
    matrix = to_probabilities(count_transitions(sequence, states))
    return Machine(name, f"S = {sequence}", states, matrix, "TB", ranks)


# Problem 2's chain, with A and B on top and B's loop above B.
CHAIN_2 = sequence_machine("chain_S2", SEQUENCE_2, STATES_2, ranks=("AB", "TG", "C"))


def draw_sequence(name: str, sequence: str, states: str, ranks: tuple[str, ...] = ()) -> None:
    """Prints the counts and probabilities of a sequence and draws its chain."""
    counts = count_transitions(sequence, states)
    count_cells = [[str(cell) for cell in row] for row in counts]
    graph = sequence_machine(name, sequence, states, ranks)
    print(f"S = {sequence}\n")
    print_matrix("Counts", states, count_cells)
    print_matrix("Probabilities", states, shown(graph.matrix))
    probability_table = table(states, shown(graph.matrix))
    report(graph, [("Counts", table(states, count_cells)), ("Probabilities", probability_table)])


def main() -> None:
    """Prints the matrices of the lab and draws one graph per machine into graphs/."""
    GRAPHS.mkdir(exist_ok=True)
    draw_sequence("chain_S", SEQUENCE, BASES)
    for graph in MACHINES:
        print_matrix(graph.title, graph.states, shown(graph.matrix))
        report(graph, [("Probabilities", table(graph.states, shown(graph.matrix)))])
    draw_sequence(CHAIN_2.name, SEQUENCE_2, STATES_2, CHAIN_2.ranks)


if __name__ == "__main__":
    main()
