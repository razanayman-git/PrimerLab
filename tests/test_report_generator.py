"""Tests for CSV, FASTA, TXT, and ReportLab PDF report generation."""

from modules.config import APERWeights, DEFAULT_EXAMPLE_SEQUENCE, DesignParameters
from modules.primer_design import run_primer3_design
from modules.primer_evaluation import evaluate_all_candidates
from modules.primer_filtering import apply_hard_constraints
from modules.primer_ranking import rank_accepted_candidates
from modules.quality_scoring import score_all_candidates
from modules.recommendation_engine import generate_recommendation_explanation
from modules.report_generator import (
    generate_csv_bytes,
    generate_pdf_report,
    generate_primers_fasta,
    generate_txt_report,
)
from modules.validation import validate_sequence_record


def test_all_report_exports_functional():
    parsed, errs = validate_sequence_record("DemoSeq", "Demo", DEFAULT_EXAMPLE_SEQUENCE)
    assert not errs and parsed is not None
    params = DesignParameters()
    weights = APERWeights()

    design_res = run_primer3_design(parsed, params)
    evaluated = evaluate_all_candidates(design_res.candidates, parsed.sequence, params)
    summary = apply_hard_constraints(
        evaluated, params, design_res.requested_count, design_res.returned_count, design_res.duplicates_removed
    )
    score_all_candidates(evaluated, params, weights)
    ranked, top_n = rank_accepted_candidates(evaluated, mode="primer3", top_n=5)
    explanation = generate_recommendation_explanation(ranked, params, weights, ranking_mode="primer3")

    csv_all = generate_csv_bytes(evaluated)
    csv_top = generate_csv_bytes(top_n)
    fasta_bytes = generate_primers_fasta(top_n, parsed.identifier)
    txt_bytes = generate_txt_report(parsed, params, weights, summary, top_n, explanation, "primer3")
    pdf_bytes = generate_pdf_report(parsed, params, weights, summary, top_n, explanation, "primer3")

    assert b"Candidate_ID" in csv_all
    assert b"Forward_Primer_5_3" in csv_top
    assert fasta_bytes.startswith(b">DemoSeq_Rank1_")
    assert b"University of Baghdad" in txt_bytes
    assert pdf_bytes.startswith(b"%PDF-")
    assert len(pdf_bytes) > 2000
