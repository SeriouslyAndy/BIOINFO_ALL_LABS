# @author: SeriouslyAndy(JavaKet)
# @date: 20-11-2026

"""Tests for needleman_wunsch.py."""

import random
from functools import cache

from needleman_wunsch import GAP_LETTER, S1, S2, align, format_matrix, share


def rescore(top: str, bottom: str, match: int, mismatch: int, gap: int) -> int:
    """The score of an alignment, column by column."""
    total = 0
    for x, y in zip(top, bottom):
        if GAP_LETTER in (x, y):
            total += gap
        else:
            total += match if x == y else mismatch
    return total


def best_score(a: str, b: str, match: int, mismatch: int, gap: int) -> int:
    """The optimal score by plain recursion, to check the matrix against."""

    @cache
    def best(i: int, j: int) -> int:
        if i == 0 or j == 0:
            return (i + j) * gap
        pair = match if a[i - 1] == b[j - 1] else mismatch
        return max(best(i - 1, j - 1) + pair, best(i - 1, j) + gap, best(i, j - 1) + gap)

    return best(len(a), len(b))


def test_lab_example_has_two_mismatches_and_no_gaps() -> None:
    alignment = align(S1, S2)
    assert (alignment.top, alignment.bottom) == (S1, S2)
    assert alignment.middle == "|.||||.|||||||||"
    assert (alignment.matches, alignment.mismatches, alignment.gaps) == (14, 2, 0)
    assert alignment.score == 12


def test_a_missing_letter_becomes_one_gap() -> None:
    alignment = align("ACGTACGT", "ACGACGT")
    assert alignment.top == "ACGTACGT"
    assert alignment.bottom == "ACG-ACGT"
    assert alignment.score == 6


def test_empty_sequence_is_all_gaps() -> None:
    alignment = align("ACG", "")
    assert (alignment.top, alignment.bottom) == ("ACG", "---")
    assert alignment.path == [(0, 0), (1, 0), (2, 0), (3, 0)]
    assert alignment.score == -3


def test_random_alignments_are_optimal_and_consistent() -> None:
    rng = random.Random(7)
    for _ in range(200):
        a = "".join(rng.choices("ACGT", k=rng.randint(0, 12)))
        b = "".join(rng.choices("ACGT", k=rng.randint(0, 12)))
        match, mismatch, gap = rng.randint(1, 3), rng.randint(-3, 0), rng.randint(-3, -1)
        alignment = align(a, b, match, mismatch, gap)
        assert alignment.top.replace(GAP_LETTER, "") == a
        assert alignment.bottom.replace(GAP_LETTER, "") == b
        assert alignment.score == best_score(a, b, match, mismatch, gap)
        assert alignment.score == rescore(alignment.top, alignment.bottom, match, mismatch, gap)
        assert alignment.path[0] == (0, 0) and alignment.path[-1] == (len(a), len(b))


def test_matrix_marks_the_path() -> None:
    lines = format_matrix(align("AC", "AC"))
    assert lines == [
        "      -    A    C",
        " -   0*  -1   -2 ",
        " A  -1    1*   0 ",
        " C  -2    0    2*",
    ]


def test_share_handles_an_empty_alignment() -> None:
    assert share(14, 16) == "14/16 (87.5%)"
    assert share(0, 0) == "0/0 (0.0%)"
