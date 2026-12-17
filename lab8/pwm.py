# @author: SeriouslyAndy(JavaKet)
# @date: 27-11-2026

"""Position weight matrices: build one from example motifs and scan a genome with it.

For each position j of the motifs and each base b:

    Count(b, j) = how many motifs have b at j, or PSEUDOCOUNT if none do
    Freq(b, j)  = Count(b, j) / N
    Score(b, j) = ln(Freq(b, j) / BACKGROUND)

A window of the genome scores the sum of Score(base at j, j) over its W positions, so windows
that look like the motifs score high.
"""

import math
from collections.abc import Iterable
from dataclasses import dataclass

MOTIFS = [
    "GAGGTAAAC",
    "TCCGTAAGT",
    "CAGGTTGGA",
    "ACAGTCAGT",
    "TAGGTCATT",
    "TAGGTACTG",
    "ATGGTAACT",
    "CAGGTATAC",
    "TGTGTGAGT",
    "AAGGTAAGT",
]
PSEUDOCOUNT = 1e-6
BACKGROUND = 0.25
BASES = "ACGT"


@dataclass(frozen=True)
class Pwm:
    """The three matrices of a motif set. Each has one row per base, in BASES order."""

    motifs: list[str]
    counts: list[list[float]]
    frequencies: list[list[float]]
    scores: list[list[float]]

    @property
    def width(self) -> int:
        return len(self.motifs[0])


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


def build(motifs: list[str]) -> Pwm:
    """The count, frequency and log-likelihood matrices of motifs, which must share a length."""
    if not motifs:
        raise ValueError("no motifs")
    width = len(motifs[0])
    if any(len(motif) != width or clean(motif) != motif for motif in motifs):
        raise ValueError("motifs must be A, C, G and T only, all of the same length")
    counts = [
        [float(sum(motif[j] == base for motif in motifs)) or PSEUDOCOUNT for j in range(width)]
        for base in BASES
    ]
    frequencies = [[count / len(motifs) for count in row] for row in counts]
    scores = [[math.log(frequency / BACKGROUND) for frequency in row] for row in frequencies]
    return Pwm(motifs, counts, frequencies, scores)


def scan(target: str, pwm: Pwm) -> list[float]:
    """The score of every window of target, one base apart. scores[i] starts at target[i]."""
    rows = {base: row for base, row in zip(BASES, pwm.scores)}
    width = pwm.width
    return [
        sum(rows[base][j] for j, base in enumerate(target[i : i + width]))
        for i in range(len(target) - width + 1)
    ]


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


def base_counts(dna: str) -> list[int]:
    """How many times each of BASES appears in dna."""
    return [dna.count(base) for base in BASES]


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


def format_matrix(title: str, pwm: Pwm, rows: list[list[float]], spec: str) -> list[str]:
    """One matrix as table lines, positions across and bases down."""
    lines = [title, "   " + " ".join(f"{j:8d}" for j in range(1, pwm.width + 1))]
    for base, row in zip(BASES, rows):
        lines.append(f"{base}  " + " ".join(f"{value:{spec}}" for value in row))
    return lines
