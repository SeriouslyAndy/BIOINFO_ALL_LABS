# @author: SeriouslyAndy(JavaKet)
# @date: 27-11-2026

"""Tests for pwm.py."""

import math

import pytest

from pwm import MOTIFS, PSEUDOCOUNT, Hit, build, clean, find_hits, read_fasta, scan


def test_lab_motifs_count_matrix() -> None:
    pwm = build(MOTIFS)
    assert pwm.width == 9
    assert [row[3] for row in pwm.counts] == [PSEUDOCOUNT, PSEUDOCOUNT, 10, PSEUDOCOUNT]
    assert [row[4] for row in pwm.counts] == [PSEUDOCOUNT, PSEUDOCOUNT, PSEUDOCOUNT, 10]
    assert pwm.frequencies[2][3] == 1
    assert pwm.scores[2][3] == pytest.approx(math.log(4))
    for j in range(pwm.width):
        assert sum(row[j] for row in pwm.counts) == pytest.approx(len(MOTIFS))


def test_unequal_or_bad_motifs_are_refused() -> None:
    with pytest.raises(ValueError):
        build(["ACGT", "ACG"])
    with pytest.raises(ValueError):
        build(["ACGN"])
    with pytest.raises(ValueError):
        build([])


def test_scan_sums_the_scores_of_each_window() -> None:
    pwm = build(["AC", "AG"])
    scores = scan("ACAG", pwm)
    assert len(scores) == 3
    assert scores[0] == pytest.approx(math.log(4) + math.log(2))
    assert scores[1] == pytest.approx(2 * math.log(PSEUDOCOUNT / 2 / 0.25))
    assert scores[2] == pytest.approx(scores[0])


def test_the_best_window_is_a_planted_motif() -> None:
    pwm = build(MOTIFS)
    dna = "TTTTTTTTTT" + "AAGGTAAGT" + "TTTTTTTTTT"
    scores = scan(dna, pwm)
    assert max(range(len(scores)), key=lambda i: scores[i]) == 10


def test_neighbouring_windows_make_one_hit() -> None:
    hits = find_hits([0, 5, 7, 6, 0, 4, 0], threshold=4)
    assert hits == [Hit(2, 4, 3, 7), Hit(6, 6, 6, 4)]
    assert find_hits([1, 2], threshold=4) == []


def test_read_fasta_joins_records_and_cleans() -> None:
    assert read_fasta([">first\n", "acg\n", "tn\n", ">second\n", "GG\n"], "x") == (
        "first",
        "ACGTGG",
    )
    assert read_fasta(["ACGT\n"], "plain.txt") == ("plain.txt", "ACGT")
    assert clean("a c-g\nT") == "ACGT"
