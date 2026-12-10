"""Tests for APER weighted quality scoring, normalization, zero-weight, and missing-data policies."""

import pytest

from modules.config import APERWeights, DesignParameters
from modules.primer_evaluation import EvaluatedCandidate
from modules.quality_scoring import (
    bounded_target_suitability,
    score_all_candidates,
    thermo_structure_suitability,
)
from modules.specificity import LocalSpecificityResult
from modules.thermodynamics import ThermoStructureResult


def _make_thermo(found: bool = False, tm: float = 0.0, unavailable: str | None = None) -> ThermoStructureResult:
    return ThermoStructureResult(
        structure_found=found,
        tm_c=tm,
        dg_cal_mol=0.0,
        dh_cal_mol=0.0,
        ds_cal_mol_k=0.0,
        dg_kcal_mol=0.0,
        dh_kcal_mol=0.0,
        unavailable_reason=unavailable,
    )


def _make_accepted_candidate(**overrides) -> EvaluatedCandidate:
    defaults = dict(
        candidate_id="CAND-001",
        primer3_index=0,
        forward_seq="ATGGCTAGCTGATCGATGCA",
        reverse_seq="TCAGTCGTACGATCGTAGCA",
        amplicon_seq="A" * 120,
        forward_start_0=0,
        forward_end_0=19,
        forward_start_1=1,
        forward_end_1=20,
        forward_len=20,
        reverse_start_0=100,
        reverse_end_0=119,
        reverse_start_1=101,
        reverse_end_1=120,
        reverse_len=20,
        amplicon_len=120,
        primer3_product_size=120,
        forward_tm=60.0,
        reverse_tm=60.0,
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
        forward_hairpin=_make_thermo(False),
        reverse_hairpin=_make_thermo(False),
        forward_homodimer=_make_thermo(False),
        reverse_homodimer=_make_thermo(False),
        heterodimer=_make_thermo(False),
        specificity=LocalSpecificityResult([0], [100], 1, 1, [], False, "Unique"),
        primer3_pair_penalty=0.0,
        status="Accepted",
    )
    defaults.update(overrides)
    return EvaluatedCandidate(**defaults)


def test_bounded_suitability_and_boundary_optimal():
    assert bounded_target_suitability(60.0, 58.0, 60.0, 62.0) == pytest.approx(1.0)
    assert bounded_target_suitability(59.0, 58.0, 60.0, 62.0) == pytest.approx(0.5)
    assert bounded_target_suitability(58.0, 58.0, 60.0, 62.0) == pytest.approx(0.0)
    # Optimal == upper edge case
    assert bounded_target_suitability(62.0, 58.0, 62.0, 62.0) == pytest.approx(1.0)


def test_perfect_candidate_scores_100_and_bounded():
    params = DesignParameters()
    weights = APERWeights()
    c = _make_accepted_candidate()
    score_all_candidates([c], params, weights)
    assert c.aper_score == pytest.approx(100.0)
    assert 0.0 <= c.aper_score <= 100.0


def test_weight_normalization_and_zero_weight():
    params = DesignParameters()
    # Sum = 50 -> normalized to 100%
    weights = APERWeights(0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    c = _make_accepted_candidate(forward_tm=59.0, reverse_tm=59.0)
    score_all_candidates([c], params, weights)
    assert c.aper_score == pytest.approx(50.0)


def test_missing_thermo_never_replaced_with_zero():
    params = DesignParameters()
    weights = APERWeights()
    missing_hp = _make_thermo(False, 0.0, unavailable="Missing thermodynamic data")
    assert thermo_structure_suitability(missing_hp, 47.0) is None

    c = _make_accepted_candidate(forward_hairpin=missing_hp)
    score_all_candidates([c], params, weights)
    assert c.aper_score is None
    assert c.aper_unavailable_reason is not None


def test_rejected_candidate_receives_no_aper_score():
    params = DesignParameters()
    weights = APERWeights()
    c = _make_accepted_candidate(status="Rejected")
    score_all_candidates([c], params, weights)
    assert c.aper_score is None
