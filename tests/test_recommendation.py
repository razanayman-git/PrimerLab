"""Tests for the deterministic explainable recommendation engine."""

from modules.config import APERWeights, DEFAULT_EXAMPLE_SEQUENCE, DesignParameters
from modules.primer_design import run_primer3_design
from modules.primer_evaluation import evaluate_all_candidates
from modules.primer_filtering import apply_hard_constraints
from modules.primer_ranking import rank_accepted_candidates
from modules.quality_scoring import score_all_candidates
from modules.recommendation_engine import generate_recommendation_explanation
from modules.validation import validate_sequence_record


def test_recommendation_matches_actual_values_and_no_overclaiming():
    parsed, errs = validate_sequence_record("Demo", "Demo", DEFAULT_EXAMPLE_SEQUENCE)
    assert not errs and parsed is not None
    params = DesignParameters()
    weights = APERWeights()

    design_res = run_primer3_design(parsed, params)
    evaluated = evaluate_all_candidates(design_res.candidates, parsed.sequence, params)
    apply_hard_constraints(evaluated, params, design_res.requested_count, design_res.returned_count, design_res.duplicates_removed)
    score_all_candidates(evaluated, params, weights)
    ranked, _ = rank_accepted_candidates(evaluated, mode="aper_weighted", top_n=5)

    exp = generate_recommendation_explanation(ranked, params, weights, ranking_mode="aper_weighted")
    assert exp is not None
    best = exp.recommended_candidate
    assert best.candidate_id in exp.summary_paragraph
    assert f"{best.amplicon_len} bp" in exp.summary_paragraph
    assert "experimentally validated" not in exp.summary_paragraph.lower()
    if len(ranked) >= 2:
        assert exp.comparison_with_rank2 is not None
        assert ranked[1].candidate_id in exp.comparison_with_rank2
    assert len(exp.breakdown_rows) == 7
