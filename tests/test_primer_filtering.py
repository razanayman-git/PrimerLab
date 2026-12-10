"""Tests for APER Stages 3 & 4: hard-constraint filtering, rejection reasons, and advisory warnings."""

import pytest

from modules.config import DesignParameters
from modules.primer_evaluation import EvaluatedCandidate
from modules.primer_filtering import apply_hard_constraints
from modules.specificity import LocalSpecificityResult
from modules.thermodynamics import ThermoStructureResult


def _make_thermo(found: bool = False, tm: float = 0.0, dg_kcal: float = 0.0) -> ThermoStructureResult:
    return ThermoStructureResult(
        structure_found=found,
        tm_c=tm,
        dg_cal_mol=dg_kcal * 1000.0,
        dh_cal_mol=0.0,
        ds_cal_mol_k=0.0,
        dg_kcal_mol=dg_kcal,
        dh_kcal_mol=0.0,
    )


def _make_candidate(**overrides) -> EvaluatedCandidate:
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
        reverse_tm=60.2,
        delta_tm=0.2,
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
        primer3_pair_penalty=0.25,
    )
    defaults.update(overrides)
    return EvaluatedCandidate(**defaults)


def test_accept_valid_candidate():
    params = DesignParameters()
    c = _make_candidate()
    summary = apply_hard_constraints([c], params, requested_count=10, returned_count=1, duplicates_removed=0)
    assert c.status == "Accepted"
    assert c.rejection_reasons == []
    assert summary.accepted_count == 1
    assert summary.rejected_count == 0
    assert summary.acceptance_rate == pytest.approx(100.0)


def test_reject_length_tm_gc_amplicon_and_thermo_multi_reasons():
    params = DesignParameters()
    c_bad = _make_candidate(
        candidate_id="CAND-BAD",
        forward_len=15,            # violates min 18
        forward_tm=52.0,           # violates min 58
        delta_tm=8.2,              # violates max 2.0
        reverse_gc=72.0,           # violates max 60
        amplicon_len=260,          # violates max 200
        primer3_product_size=260,
        forward_homopolymer=6,     # violates max 4
        forward_hairpin=_make_thermo(True, tm=55.0, dg_kcal=-4.0),   # violates 47.0
        heterodimer=_make_thermo(True, tm=52.0, dg_kcal=-5.0),       # violates 47.0
    )
    summary = apply_hard_constraints([c_bad], params, requested_count=10, returned_count=1, duplicates_removed=0)
    assert c_bad.status == "Rejected"
    assert len(c_bad.rejection_reasons) >= 8
    assert summary.rejected_count == 1
    assert summary.total_rejection_events >= 6
    assert summary.rejection_rate == pytest.approx(100.0)


def test_advisory_warnings_do_not_reject_accepted_candidate():
    params = DesignParameters()
    c_warn = _make_candidate(
        specificity=LocalSpecificityResult([0, 300], [100], 2, 1, [(300, 119, 100)], True, "Advisory: 2 exact matches"),
    )
    summary = apply_hard_constraints([c_warn], params, requested_count=5, returned_count=1, duplicates_removed=0)
    assert c_warn.status == "Accepted"
    assert len(c_warn.advisory_warnings) >= 1
    assert summary.accepted_count == 1


def test_zero_evaluated_acceptance_rate_is_none():
    params = DesignParameters()
    summary = apply_hard_constraints([], params, requested_count=100, returned_count=0, duplicates_removed=0)
    assert summary.acceptance_rate is None
    assert summary.rejection_rate is None
