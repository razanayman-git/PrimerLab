"""Tests for real Primer3-py primer design with probe design disabled."""

from modules.config import DEFAULT_EXAMPLE_SEQUENCE, DesignParameters
from modules.primer_design import build_primer3_configs, run_primer3_design
from modules.sequence_analysis import compute_reverse_complement
from modules.validation import validate_sequence_record


def test_probe_design_explicitly_disabled():
    parsed, errs = validate_sequence_record("Demo", "Demo", DEFAULT_EXAMPLE_SEQUENCE)
    assert not errs and parsed is not None
    params = DesignParameters()
    _, global_args = build_primer3_configs(parsed, params)
    assert global_args["PRIMER_PICK_LEFT_PRIMER"] == 1
    assert global_args["PRIMER_PICK_RIGHT_PRIMER"] == 1
    assert global_args["PRIMER_PICK_INTERNAL_OLIGO"] == 0


def test_primer3_returns_valid_candidates_and_coordinates():
    parsed, errs = validate_sequence_record("Demo", "Demo", DEFAULT_EXAMPLE_SEQUENCE)
    assert not errs and parsed is not None
    params = DesignParameters()
    res = run_primer3_design(parsed, params)
    assert res.probe_disabled_verified is True
    assert res.returned_count >= 1
    assert res.unique_count >= 1

    c0 = res.candidates[0]
    assert len(c0.amplicon_seq) == c0.primer3_product_size
    assert c0.amplicon_seq.startswith(c0.forward_seq)
    assert c0.amplicon_seq.endswith(compute_reverse_complement(c0.reverse_seq))


def test_no_candidates_on_impossible_tm():
    parsed, _ = validate_sequence_record("AT_Rich", "AT_Rich", "ATATATATAT" * 30)
    assert parsed is not None
    params = DesignParameters(min_tm=75.0, opt_tm=77.0, max_tm=80.0, min_gc=70.0, opt_gc=75.0, max_gc=80.0)
    res = run_primer3_design(parsed, params)
    assert res.returned_count == 0
    assert res.unique_count == 0
    assert len(res.suggestions) >= 1
