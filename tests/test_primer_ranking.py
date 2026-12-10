"""Tests for APER primer ranking, tie-breaking, top-5 selection, and weight recalculation."""

from modules.config import APERWeights, DesignParameters
from modules.primer_evaluation import EvaluatedCandidate
from modules.primer_ranking import rank_accepted_candidates
from modules.quality_scoring import score_all_candidates
from modules.specificity import LocalSpecificityResult
from modules.thermodynamics import ThermoStructureResult


def _make_thermo() -> ThermoStructureResult:
    return ThermoStructureResult(False, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)


def _make_cand(cid: str, status: str, penalty: float, tm: float, amp: int) -> EvaluatedCandidate:
    return EvaluatedCandidate(
        candidate_id=cid,
        primer3_index=0,
        forward_seq="ATGGCTAGCTGATCGATGCA",
        reverse_seq="TCAGTCGTACGATCGTAGCA",
        amplicon_seq="A" * amp,
        forward_start_0=0,
        forward_end_0=19,
        forward_start_1=1,
        forward_end_1=20,
        forward_len=20,
        reverse_start_0=amp - 20,
        reverse_end_0=amp - 1,
        reverse_start_1=amp - 19,
        reverse_end_1=amp,
        reverse_len=20,
        amplicon_len=amp,
        primer3_product_size=amp,
        forward_tm=tm,
        reverse_tm=tm,
        delta_tm=0.0,
        forward_wallace_tm=60.0,
        reverse_wallace_tm=60.0,
        forward_gc=50.0,
        reverse_gc=50.0,
        forward_homopolymer=2,
        reverse_homopolymer=2,
        max_homopolymer=2,
        forward_has_ambiguous=False,
        reverse_has_ambiguous=False,
        forward_template_match=True,
        reverse_template_match=True,
        valid_orientation=True,
        forward_hairpin=_make_thermo(),
        reverse_hairpin=_make_thermo(),
        forward_homodimer=_make_thermo(),
        reverse_homodimer=_make_thermo(),
        heterodimer=_make_thermo(),
        specificity=LocalSpecificityResult([0], [amp - 20], 1, 1, [], False, "Unique"),
        primer3_pair_penalty=penalty,
        status=status,
    )


def test_ranking_excludes_rejected_and_selects_top_5():
    params = DesignParameters()
    weights = APERWeights()
    pool = [
        _make_cand("CAND-REJ", "Rejected", 0.01, 60.0, 120),
        _make_cand("CAND-001", "Accepted", 0.50, 60.0, 120),
        _make_cand("CAND-002", "Accepted", 0.10, 59.0, 120),
        _make_cand("CAND-003", "Accepted", 0.30, 60.0, 180),
        _make_cand("CAND-004", "Accepted", 0.80, 58.5, 190),
        _make_cand("CAND-005", "Accepted", 0.20, 60.0, 120),
        _make_cand("CAND-006", "Accepted", 0.40, 61.5, 150),
    ]
    score_all_candidates(pool, params, weights)

    # Mode A: Primer3 penalty ascending
    ranked_p3, top5_p3 = rank_accepted_candidates(pool, mode="primer3", top_n=5)
    assert len(ranked_p3) == 6
    assert len(top5_p3) == 5
    assert all(c.candidate_id != "CAND-REJ" for c in ranked_p3)
    assert top5_p3[0].candidate_id == "CAND-002"

    # Mode B: APER weighted descending (CAND-005 has optimal Tm=60 & amp=120, beats CAND-001 on tie-breaker penalty 0.20 < 0.50)
    ranked_aper, top5_aper = rank_accepted_candidates(pool, mode="aper_weighted", top_n=5)
    assert top5_aper[0].candidate_id == "CAND-005"
    assert top5_aper[1].candidate_id == "CAND-001"


def test_recalculation_after_weight_change():
    params = DesignParameters()
    c_tm = _make_cand("CAND-TM", "Accepted", 0.2, 60.0, 190)   # optimal Tm, poor amplicon
    c_amp = _make_cand("CAND-AMP", "Accepted", 0.2, 58.5, 120) # poor Tm, optimal amplicon

    w_tm_heavy = APERWeights(0.80, 0.05, 0.05, 0.02, 0.03, 0.03, 0.02)
    score_all_candidates([c_tm, c_amp], params, w_tm_heavy)
    _, top = rank_accepted_candidates([c_tm, c_amp], mode="aper_weighted", top_n=5)
    assert top[0].candidate_id == "CAND-TM"

    w_amp_heavy = APERWeights(0.02, 0.05, 0.05, 0.80, 0.03, 0.03, 0.02)
    score_all_candidates([c_tm, c_amp], params, w_amp_heavy)
    _, top2 = rank_accepted_candidates([c_tm, c_amp], mode="aper_weighted", top_n=5)
    assert top2[0].candidate_id == "CAND-AMP"


def test_no_accepted_candidates():
    ranked, top = rank_accepted_candidates([_make_cand("CAND-1", "Rejected", 0.1, 60.0, 120)], mode="primer3")
    assert ranked == []
    assert top == []
