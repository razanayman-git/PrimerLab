"""Tests for biological sequence analysis calculations."""

import pytest

from modules.sequence_analysis import (
    compute_at_content,
    compute_gc_content,
    compute_reverse_complement,
    compute_sliding_window_gc,
    compute_wallace_tm,
    max_homopolymer_run,
)


def test_gc_and_at_content():
    seq = "GGCCAAAATT"  # 4 GC, 6 AT, len 10
    assert compute_gc_content(seq) == pytest.approx(40.0)
    assert compute_at_content(seq) == pytest.approx(60.0)


def test_reverse_complement():
    assert compute_reverse_complement("ATGCGTAC") == "GTACGCAT"
    assert compute_reverse_complement("5'?" if False else "AAACCCGGGTTT") == "AAACCCGGGTTT"
    assert compute_reverse_complement("AAGGTTCC") == "GGAACCTT"


def test_wallace_tm():
    # 2*(2+2) + 4*(2+2) = 8 + 16 = 24
    assert compute_wallace_tm("AATTGGCC") == pytest.approx(24.0)


def test_homopolymer_run():
    assert max_homopolymer_run("ATGCAAAATTTTGC") == 4
    assert max_homopolymer_run("ATGCGATC") == 1


def test_sliding_window_gc():
    seq = "GGGGGGGGGGAAAAAAAAAAGGGGGGGGGG"  # 30 bp
    pos, vals = compute_sliding_window_gc(seq, window_size=10, step=10)
    assert pos == [6, 16, 26]
    assert vals == [100.0, 0.0, 100.0]

    with pytest.raises(ValueError):
        compute_sliding_window_gc(seq, window_size=50)
