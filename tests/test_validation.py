"""Tests for DNA sequence parsing, validation, and design parameter validation."""

from modules.config import MAX_SEQUENCE_LENGTH, DesignParameters
from modules.validation import (
    parse_fasta_or_raw,
    validate_design_parameters,
    validate_sequence_record,
)


def test_valid_raw_and_lowercase_multiline_dna():
    raw = "atgcgtactg\nacctgatcga\t tgctagcatc" * 4
    records, errs = parse_fasta_or_raw(raw)
    assert not errs
    assert len(records) == 1
    parsed, val_errs = validate_sequence_record(*records[0], min_amplicon_size=70)
    assert not val_errs
    assert parsed is not None
    assert parsed.sequence.isupper()
    assert parsed.length == len("atgcgtactgacctgatcgatgctagcatc") * 4


def test_valid_fasta_and_multiple_records():
    fasta = (
        ">SeqA first record\n" + ("ATGCGTACTGACCTGATCGA" * 5) + "\n"
        ">SeqB second record\n" + ("GCTAGCTAGCATCGATCGAT" * 5) + "\n"
    )
    records, errs = parse_fasta_or_raw(fasta)
    assert not errs
    assert len(records) == 2
    assert records[0][0] == "SeqA"
    assert records[1][0] == "SeqB"


def test_empty_input():
    records, errs = parse_fasta_or_raw("   \n\t  ")
    assert not records
    assert len(errs) == 1
    assert "empty" in errs[0].lower()


def test_invalid_nucleotide_characters_and_rna():
    records, _ = parse_fasta_or_raw("AUGCGTAC123" * 10)
    parsed, val_errs = validate_sequence_record(*records[0])
    assert parsed is None
    assert len(val_errs) == 1
    assert "invalid" in val_errs[0].lower()
    assert "uracil" in val_errs[0].lower()


def test_ambiguous_nucleotides_detected_without_silent_mutation():
    seq = ("ATGCGTACGTAGCTAGCNRY" * 5)
    records, _ = parse_fasta_or_raw(seq)
    parsed, val_errs = validate_sequence_record(*records[0], min_amplicon_size=70)
    assert not val_errs
    assert parsed is not None
    assert parsed.num_ambiguous == 15
    assert "N" in parsed.sequence
    assert len(parsed.warnings) >= 1


def test_sequence_shorter_than_amplicon():
    seq = "ATGCGTACGTAGCTAGCTAG" * 4  # 80 bp
    records, _ = parse_fasta_or_raw(seq)
    parsed, val_errs = validate_sequence_record(*records[0], min_amplicon_size=150)
    assert parsed is None
    assert len(val_errs) == 1
    assert "too short" in val_errs[0].lower()


def test_excessively_long_input():
    seq = "ATGC" * ((MAX_SEQUENCE_LENGTH // 4) + 5)
    records, _ = parse_fasta_or_raw(seq)
    parsed, val_errs = validate_sequence_record(*records[0])
    assert parsed is None
    assert len(val_errs) == 1
    assert "exceeds" in val_errs[0].lower()


def test_parameter_validation_ranges():
    bad_params = DesignParameters(
        min_primer_len=25,
        opt_primer_len=20,
        max_primer_len=18,
        min_tm=65.0,
        opt_tm=60.0,
        max_tm=58.0,
        min_amplicon_size=300,
        opt_amplicon_size=250,
        max_amplicon_size=200,
    )
    errs = validate_design_parameters(bad_params, sequence_length=250)
    assert len(errs) >= 4
