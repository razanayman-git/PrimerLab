"""Tests for local template specificity checking."""

from modules.sequence_analysis import compute_reverse_complement
from modules.specificity import check_local_template_specificity


def test_unique_template_specificity():
    fwd = "ATGCGTACGTAGCTAGCTAG"
    rev = "CGTAGCTAGCATCGATCGAT"
    rev_rc = compute_reverse_complement(rev)
    template = "TTTTT" + fwd + ("ACGT" * 20) + rev_rc + "AAAAA"

    res = check_local_template_specificity(
        template_seq=template,
        forward_seq=fwd,
        reverse_seq=rev,
        intended_fwd_start_0=5,
        intended_rev_end_0=5 + len(fwd) + 80 + len(rev_rc) - 1,
    )
    assert res.forward_match_count == 1
    assert res.reverse_match_count == 1
    assert len(res.alternative_amplicons) == 0
    assert res.has_offtarget_in_template is False


def test_multiple_matches_and_alternative_amplicon():
    fwd = "ATGCGTACGTAGCTAGCTAG"
    rev = "CGTAGCTAGCATCGATCGAT"
    rev_rc = compute_reverse_complement(rev)
    # Repeat fwd twice so an alternative amplicon is detected
    template = fwd + ("ACGT" * 10) + fwd + ("TGCA" * 20) + rev_rc

    res = check_local_template_specificity(
        template_seq=template,
        forward_seq=fwd,
        reverse_seq=rev,
        intended_fwd_start_0=0,
        intended_rev_end_0=len(template) - 1,
    )
    assert res.forward_match_count == 2
    assert res.reverse_match_count == 1
    assert len(res.alternative_amplicons) == 1
    assert res.has_offtarget_in_template is True
