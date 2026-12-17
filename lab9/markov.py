# @author: SeriouslyAndy(JavaKet)
# @date: 04-12-2026

"""First order Markov chains of DNA, and the log-likelihood matrix that compares two of them.

A model is built from one sequence. Its transition matrix has a row per base the chain comes
from and a column per base it goes to:

    Tr(XY) = count(XY) / count(X)

The log-likelihood matrix compares a "+" model M1 with a "-" model M2:

    LLM(XY) = log2(M1(XY) / M2(XY))

and is 0 where either model never makes the step. A window of a genome scores the sum of LLM
over the steps inside it, so positive windows look more like M1 and negative ones like M2.
"""

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass

S1 = "ATCGATTCGATATCATACACGTAT"
S2 = "CTCGACTAGTATGAAGTCCACGCTTG"
WINDOW = 9
BASES = "ACGT"

Matrix = list[list[float]]


@dataclass(frozen=True)
class Model:
    """A Markov chain learned from sequence. Rows and columns follow BASES."""

    sequence: str
    nucleotides: list[int]
    pairs: list[list[int]]
    transitions: Matrix


@dataclass(frozen=True)
class Hit:
    """A run of windows that all score at least the threshold. Positions are 1-based."""

    first: int
    last: int
    best: int
    score: float


def clean(dna: str) -> str:
    """dna in upper case, without any letter that is not A, C, G or T."""
    return "".join(base for base in dna.upper() if base in BASES)


def model(sequence: str) -> Model:
    """The base counts, the dinucleotide counts and the transition matrix of sequence.

    count(X) counts every X, the last letter too, as in Tr(AC) = count(AC) / count(A).
    """
    nucleotides = [sequence.count(base) for base in BASES]
    pairs = [[0] * len(BASES) for _ in BASES]
    for x, y in zip(sequence, sequence[1:]):
        pairs[BASES.index(x)][BASES.index(y)] += 1
    transitions = [
        [count / max(total, 1) for count in row] for row, total in zip(pairs, nucleotides)
    ]
    return Model(sequence, nucleotides, pairs, transitions)


def log_likelihood(plus: Model, minus: Model) -> Matrix:
    """LLM = log2(plus / minus), step by step, with 0 where either probability is 0."""
    return [
        [math.log2(p / q) if p > 0 and q > 0 else 0.0 for p, q in zip(row_p, row_q)]
        for row_p, row_q in zip(plus.transitions, minus.transitions)
    ]


def scan(target: str, llm: Matrix, window: int) -> list[float]:
    """The score of every window of target, one base apart. scores[i] starts at target[i].

    A window of length w holds w - 1 steps. Running sums make each score one subtraction, so a
    whole genome is scanned in one pass.
    """
    running = [0.0]
    for x, y in zip(target, target[1:]):
        running.append(running[-1] + llm[BASES.index(x)][BASES.index(y)])
    return [running[i + window - 1] - running[i] for i in range(len(target) - window + 1)]


def find_hits(scores: list[float], threshold: float) -> list[Hit]:
    """Runs of neighbouring windows at or above threshold, each with its best window."""
    hits: list[Hit] = []
    for i, score in enumerate(scores, start=1):
        if score < threshold:
            continue
        if hits and hits[-1].last == i - 1:
            previous = hits[-1]
            best = i if score > previous.score else previous.best
            hits[-1] = Hit(previous.first, i, best, max(score, previous.score))
        else:
            hits.append(Hit(i, i, i, score))
    return hits


def read_fasta(lines: Iterable[str], name: str) -> tuple[str, str]:
    """The first header and all the sequence lines joined and cleaned. No header gives name."""
    header = None
    parts = []
    for line in lines:
        if line.startswith(">"):
            header = header or line[1:].strip()
        else:
            parts.append(line)
    return header or name, clean("".join(parts))


def format_matrix(title: str, rows: Sequence[Sequence[float]], spec: str) -> list[str]:
    """A 4 x 4 matrix as table lines, from bases down and to bases across."""
    lines = [title, "from\\to " + " ".join(f"{base:>8}" for base in BASES)]
    for base, row in zip(BASES, rows):
        lines.append(f"   {base}    " + " ".join(f"{value:{spec}}" for value in row))
    return lines
