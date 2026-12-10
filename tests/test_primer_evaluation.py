"""Tests for APER Stage 2: scientific property extraction."""

from modules.config import DesignParameters
from modules.primer_design import RawCandidatePair
from modules.primer_evaluation import evaluate_candidate
from modules.sequence_analysis import compute_reverse_complement


def test_evaluate_candidate_properties_and_coordinates():
    fwd = "ATGGCTAGCTGATCGATGCA"  # 20 bp
    rev = "TCAGTCGTACGATCGTAGCA"  # 20 bp
    rev_rc = compute_reverse_complement(rev)
    middle = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"  # 60 bp
    template = "TTTTT" + fwd + middle + rev_rc + "AAAAA"  # amplicon = 100 bp

    raw = RawCandidatePair(
        candidate_id="CAND-001",
        primer3_index=0,
        forward_seq=fwd,
        reverse_seq=rev,
        forward_start_0=5,
        forward_end_0=24,
        forward_len=20,
        reverse_start_0=85,
        reverse_end_0=104,
        reverse_len=20,
        amplicon_seq=template[5:105],
        primer3_product_size=100,
        primer3_pair_penalty=0.5,
    )
    params = DesignParameters()
    ev = evaluate_candidate(raw, template, params)

    assert ev.forward_start_1 == 6
    assert ev.forward_end_1 == 25
    assert ev.reverse_start_1 == 86
    assert ev.reverse_end_1 == 105
    assert ev.amplicon_len == 100
    assert ev.forward_template_match is True
    assert ev.reverse_template_match is True
    assert ev.valid_orientation is True
    assert ev.forward_tm is not None and ev.reverse_tm is not None
    assert ev.delta_tm == round(abs(ev.forward_tm - ev.reverse_tm), 2)
