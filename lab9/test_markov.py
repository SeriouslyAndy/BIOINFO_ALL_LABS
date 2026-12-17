# @author: SeriouslyAndy(JavaKet)
# @date: 04-12-2026

"""Tests for markov.py."""

import random

import pytest

from markov import BASES, S1, S2, Hit, find_hits, log_likelihood, model, read_fasta, scan

A, C, G, T = range(4)


def test_model_counts_pairs_and_divides_by_count_of_x() -> None:
    chain = model("ACAG")
    assert chain.nucleotides == [2, 1, 1, 0]
    assert chain.pairs[A] == [0, 1, 1, 0]
    assert chain.pairs[C] == [1, 0, 0, 0]
    assert chain.transitions[A] == [0, 0.5, 0.5, 0]
    assert chain.transitions[C] == [1, 0, 0, 0]
    assert chain.transitions[G] == [0, 0, 0, 0]
    assert chain.transitions[T] == [0, 0, 0, 0]


def test_lab_models() -> None:
    plus, minus = model(S1), model(S2)
    assert sum(plus.nucleotides) == len(S1)
    assert sum(sum(row) for row in plus.pairs) == len(S1) - 1
    assert sum(sum(row) for row in minus.pairs) == len(S2) - 1
    assert plus.nucleotides[A] == S1.count("A")
    assert plus.transitions[A][T] == pytest.approx(S1.count("AT") / S1.count("A"))


def test_llm_is_log2_of_the_ratio_and_zero_where_a_step_is_missing() -> None:
    plus, minus = model("ACAG"), model("ACAC")
    llm = log_likelihood(plus, minus)
    assert llm[A][C] == pytest.approx(-1)
    assert llm[C][A] == pytest.approx(1)
    assert llm[A][G] == 0


def test_scan_matches_a_window_by_window_sum() -> None:
    rng = random.Random(3)
    llm = log_likelihood(model(S1), model(S2))
    target = "".join(rng.choices(BASES, k=200))
    for window in (2, 5, 9, 200):
        expected = [
            sum(
                llm[BASES.index(x)][BASES.index(y)]
                for x, y in zip(target[i : i + window - 1], target[i + 1 : i + window])
            )
            for i in range(len(target) - window + 1)
        ]
        assert scan(target, llm, window) == pytest.approx(expected)
    assert scan("ACG", llm, 9) == []


def test_neighbouring_windows_make_one_hit() -> None:
    assert find_hits([7, 8, -1, 6], threshold=6) == [Hit(1, 2, 2, 8), Hit(4, 4, 4, 6)]


def test_read_fasta_joins_records_and_cleans() -> None:
    assert read_fasta([">one\n", "acg\n", ">two\n", "tN\n"], "x") == ("one", "ACGT")
