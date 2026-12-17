"""Tests for steps.py."""

from fractions import Fraction

from markov import ABCD, CHAIN_2
from steps import walk


def vector(*cells: str) -> tuple[Fraction, ...]:
    return tuple(Fraction(cell) for cell in cells)


def test_steps_match_the_lab_notes() -> None:
    steps = walk(ABCD, "A", 4)
    assert steps == [
        vector("0.6", "0.2", "0.2", "0"),
        vector("0.46", "0.16", "0.28", "0.1"),
        vector("0.466", "0.174", "0.22", "0.14"),
        vector("0.4596", "0.198", "0.2324", "0.11"),
    ]


def test_every_step_adds_up_to_one() -> None:
    assert all(sum(step) == 1 for step in walk(ABCD, "A", 6))


def test_problem_2_starts_like_the_notes() -> None:
    steps = walk(CHAIN_2, "A", 2)
    assert steps == [vector("0", "2/3", "0", "0", "1/3"), vector("2/9", "0", "0", "4/9", "1/3")]


def test_problem_2_gets_stuck_in_b() -> None:
    chances_of_b = [step[-1] for step in walk(CHAIN_2, "A", 30)]
    assert chances_of_b == sorted(chances_of_b)
    assert chances_of_b[-1] > Fraction(9, 10)
