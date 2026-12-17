"""Tests for markov.py."""

from fractions import Fraction

from markov import (
    BASES,
    MACHINES,
    SEQUENCE,
    SEQUENCE_2,
    STATES_2,
    check,
    count_transitions,
    show,
    to_probabilities,
)


def test_counts_match_the_lab_notes() -> None:
    expected = ((1, 3, 1, 0), (1, 2, 0, 2), (1, 0, 0, 0), (1, 0, 1, 1))
    assert count_transitions(SEQUENCE, BASES) == expected


def test_problem_2_counts_every_pair_once() -> None:
    expected = ((0, 2, 0, 0, 1), (1, 0, 0, 2, 0), (0, 1, 0, 0, 0), (1, 0, 1, 1, 0), (0, 0, 0, 0, 4))
    counts = count_transitions(SEQUENCE_2, STATES_2)
    assert counts == expected
    assert sum(map(sum, counts)) == len(SEQUENCE_2) - 1


def test_probability_rows_add_up_to_one() -> None:
    probabilities = to_probabilities(count_transitions(SEQUENCE, BASES))
    assert all(sum(row) == 1 for row in probabilities)
    assert probabilities[0] == (Fraction(1, 5), Fraction(3, 5), Fraction(1, 5), Fraction(0))


def test_letters_never_followed_by_anything_leave_a_zero_row() -> None:
    zero, one = Fraction(0), Fraction(1)
    assert to_probabilities(count_transitions("AT", "AT")) == ((zero, one), (zero, zero))


def test_verdicts_match_the_lab_notes() -> None:
    answers = {graph.title: check(graph.states, graph.matrix)[0] for graph in MACHINES}
    assert answers == {
        "Machine 1": False,
        "Machine 2": False,
        "Machine 3": True,
        "Machine 4": True,
        "Machine ABC": True,
        "Machine ABCD": True,
    }


def test_show_writes_probabilities_like_the_notes() -> None:
    assert [show(Fraction(p)) for p in ("1", "0", "1/2", "1/3", "0.2")] == [
        "1",
        "0",
        "0.5",
        "0.33",
        "0.2",
    ]
