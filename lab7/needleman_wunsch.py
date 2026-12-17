# @author: SeriouslyAndy(JavaKet)
# @date: 20-11-2026

"""Global alignment of two DNA sequences with the Needleman-Wunsch algorithm.

F[i][j] is the best score for aligning the first i letters of a with the first j letters of b.
The first row and column are gaps only, and every other cell is the best of three moves:

    diagonal  F[i-1][j-1] + match or mismatch
    up        F[i-1][j]   + gap  (a letter of a against a gap)
    left      F[i][j-1]   + gap  (a letter of b against a gap)

The alignment is read back from F[n][m] to F[0][0]. When moves tie, diagonal wins over up and up
wins over left.
"""

from dataclasses import dataclass

S1 = "ACCGTGAAGCCAATAC"
S2 = "AGCGTGCAGCCAATAC"
MATCH = 1
MISMATCH = -1
GAP = -1

GAP_LETTER = "-"
SAME = "|"
DIFFERENT = "."


@dataclass(frozen=True)
class Moves:
    """Which moves into a cell reach its best score. All three can be true at once."""

    diagonal: bool
    up: bool
    left: bool


@dataclass(frozen=True)
class Alignment:
    """The full result: the score matrix, its moves, the traceback path and the aligned text.

    path runs from (0, 0) to (len(a), len(b)). top, middle and bottom are the three lines of the
    alignment, middle with SAME under a match and DIFFERENT under a mismatch.
    """

    a: str
    b: str
    match: int
    mismatch: int
    gap: int
    scores: list[list[int]]
    moves: list[list[Moves]]
    path: list[tuple[int, int]]
    top: str
    middle: str
    bottom: str

    @property
    def score(self) -> int:
        return self.scores[-1][-1]

    @property
    def length(self) -> int:
        return len(self.top)

    @property
    def matches(self) -> int:
        return self.middle.count(SAME)

    @property
    def mismatches(self) -> int:
        return self.middle.count(DIFFERENT)

    @property
    def gaps(self) -> int:
        return self.length - self.matches - self.mismatches


def fill(
    a: str, b: str, match: int, mismatch: int, gap: int
) -> tuple[list[list[int]], list[list[Moves]]]:
    """The score matrix F and the best moves into each of its cells.

    Cells of the first row and column hold i + j gaps and can only be reached along their edge.
    Every other cell is overwritten below.
    """
    rows, columns = range(len(a) + 1), range(len(b) + 1)
    scores = [[(i + j) * gap for j in columns] for i in rows]
    moves = [[Moves(False, i > 0, j > 0) for j in columns] for i in rows]
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            pair = match if a[i - 1] == b[j - 1] else mismatch
            diagonal = scores[i - 1][j - 1] + pair
            up = scores[i - 1][j] + gap
            left = scores[i][j - 1] + gap
            best = max(diagonal, up, left)
            scores[i][j] = best
            moves[i][j] = Moves(diagonal == best, up == best, left == best)
    return scores, moves


def traceback(moves: list[list[Moves]]) -> list[tuple[int, int]]:
    """The cells of the optimal path from (0, 0) to the bottom right corner."""
    i, j = len(moves) - 1, len(moves[0]) - 1
    path = [(i, j)]
    while i > 0 or j > 0:
        move = moves[i][j]
        if move.diagonal:
            i, j = i - 1, j - 1
        elif move.up:
            i -= 1
        else:
            j -= 1
        path.append((i, j))
    return path[::-1]


def align(
    a: str, b: str, match: int = MATCH, mismatch: int = MISMATCH, gap: int = GAP
) -> Alignment:
    """The optimal global alignment of a and b under linear gap scoring."""
    scores, moves = fill(a, b, match, mismatch, gap)
    path = traceback(moves)
    top, middle, bottom = [], [], []
    for (i0, j0), (i1, j1) in zip(path, path[1:]):
        x = a[i1 - 1] if i1 > i0 else GAP_LETTER
        y = b[j1 - 1] if j1 > j0 else GAP_LETTER
        if GAP_LETTER in (x, y):
            middle.append(" ")
        else:
            middle.append(SAME if x == y else DIFFERENT)
        top.append(x)
        bottom.append(y)
    return Alignment(
        a,
        b,
        match,
        mismatch,
        gap,
        scores,
        moves,
        path,
        "".join(top),
        "".join(middle),
        "".join(bottom),
    )


def share(count: int, total: int) -> str:
    """count out of total, with its percentage: "14/16 (87.5%)"."""
    percent = count / total * 100 if total else 0
    return f"{count}/{total} ({percent:.1f}%)"


def format_matrix(alignment: Alignment) -> list[str]:
    """F as table lines, b along the top and a down the side. * marks the traceback path."""
    on_path = set(alignment.path)
    lines = ["      -" + "".join(f"{letter:>5}" for letter in alignment.b)]
    for i, row in enumerate(alignment.scores):
        label = " -" if i == 0 else " " + alignment.a[i - 1]
        cells = "".join(
            f"{value:4d}{'*' if (i, j) in on_path else ' '}" for j, value in enumerate(row)
        )
        lines.append(label + cells)
    return lines


def format_alignment(alignment: Alignment) -> list[str]:
    """The aligned sequences and the summary numbers, as text lines."""
    total = alignment.length
    return [
        "S1  " + alignment.top,
        "    " + alignment.middle,
        "S2  " + alignment.bottom,
        "",
        f"Length:     {total}",
        f"Identity:   {share(alignment.matches, total)}",
        f"Mismatches: {share(alignment.mismatches, total)}",
        f"Gaps:       {share(alignment.gaps, total)}",
        f"Score:      {alignment.score}",
    ]
