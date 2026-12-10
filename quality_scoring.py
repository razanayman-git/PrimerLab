"""APER Weighted Quality Scoring module (transparent, configurable multi-criteria suitability)."""

from typing import Dict, List, Optional

from modules.config import APERWeights, CRITERION_LABELS, DesignParameters
from modules.primer_evaluation import EvaluatedCandidate
from modules.thermodynamics import ThermoStructureResult


def _clip01(value: float) -> float:
    return max(0.0, min(1.0, float(value)))


def bounded_target_suitability(
    value: Optional[float],
    lower: float,
    optimal: float,
    upper: float,
) -> Optional[float]:
    """Bounded piecewise-linear suitability score in [0, 1] relative to target O within [L, U].

    Handles edge cases where optimal == lower or optimal == upper.
    """
    if value is None:
        return None
    x = float(value)
    if x < lower or x > upper:
        return 0.0
    if x == optimal:
        return 1.0
    if x < optimal:
        denom = optimal - lower
        return _clip01((x - lower) / denom) if denom > 0.0 else 0.0
    denom = upper - optimal
    return _clip01((upper - x) / denom) if denom > 0.0 else 0.0


def tm_compatibility_suitability(delta_tm: Optional[float], max_tm_diff: float) -> Optional[float]:
    """Smaller ΔTm within [0, max_tm_diff] yields higher suitability in [0, 1]."""
    if delta_tm is None:
        return None
    if delta_tm < 0.0:
        return None
    if max_tm_diff <= 0.0:
        return 1.0 if delta_tm == 0.0 else 0.0
    return _clip01(1.0 - (delta_tm / max_tm_diff))


def thermo_structure_suitability(
    thermo: ThermoStructureResult,
    max_tm_threshold: float,
) -> Optional[float]:
    """Normalize a Primer3 thermodynamic secondary structure result into [0, 1].

    Policy:
    - If thermodynamic calculation was unavailable (unavailable_reason set), return None (never substitute 0).
    - If no secondary structure was predicted (structure_found == False), return 1.0.
    - If a structure was predicted, suitability decreases linearly as structure Tm approaches
      max_tm_threshold: score = clip(1.0 - max(0.0, tm_c) / max_tm_threshold, 0, 1).
    """
    if thermo.unavailable_reason is not None:
        return None
    if not thermo.structure_found:
        return 1.0
    if max_tm_threshold <= 0.0:
        return 0.0
    return _clip01(1.0 - (max(0.0, thermo.tm_c) / max_tm_threshold))


def compute_criterion_scores(
    candidate: EvaluatedCandidate,
    params: DesignParameters,
) -> Dict[str, Optional[float]]:
    """Compute all 7 normalized criterion suitability scores s_i in [0, 1] for a candidate."""
    fwd_tm_s = bounded_target_suitability(candidate.forward_tm, params.min_tm, params.opt_tm, params.max_tm)
    rev_tm_s = bounded_target_suitability(candidate.reverse_tm, params.min_tm, params.opt_tm, params.max_tm)
    tm_suit = ((fwd_tm_s + rev_tm_s) / 2.0) if (fwd_tm_s is not None and rev_tm_s is not None) else None

    tm_compat = tm_compatibility_suitability(candidate.delta_tm, params.max_tm_diff)

    fwd_gc_s = bounded_target_suitability(candidate.forward_gc, params.min_gc, params.opt_gc, params.max_gc)
    rev_gc_s = bounded_target_suitability(candidate.reverse_gc, params.min_gc, params.opt_gc, params.max_gc)
    gc_suit = ((fwd_gc_s + rev_gc_s) / 2.0) if (fwd_gc_s is not None and rev_gc_s is not None) else None

    amp_suit = bounded_target_suitability(
        float(candidate.amplicon_len),
        float(params.min_amplicon_size),
        float(params.opt_amplicon_size),
        float(params.max_amplicon_size),
    )

    fwd_hp_s = thermo_structure_suitability(candidate.forward_hairpin, params.max_hairpin_tm)
    rev_hp_s = thermo_structure_suitability(candidate.reverse_hairpin, params.max_hairpin_tm)
    hairpin_qual = ((fwd_hp_s + rev_hp_s) / 2.0) if (fwd_hp_s is not None and rev_hp_s is not None) else None

    fwd_hd_s = thermo_structure_suitability(candidate.forward_homodimer, params.max_homodimer_tm)
    rev_hd_s = thermo_structure_suitability(candidate.reverse_homodimer, params.max_homodimer_tm)
    homodimer_qual = ((fwd_hd_s + rev_hd_s) / 2.0) if (fwd_hd_s is not None and rev_hd_s is not None) else None

    heterodimer_qual = thermo_structure_suitability(candidate.heterodimer, params.max_heterodimer_tm)

    return {
        "tm_suitability": round(tm_suit, 4) if tm_suit is not None else None,
        "tm_compatibility": round(tm_compat, 4) if tm_compat is not None else None,
        "gc_suitability": round(gc_suit, 4) if gc_suit is not None else None,
        "amplicon_suitability": round(amp_suit, 4) if amp_suit is not None else None,
        "hairpin_quality": round(hairpin_qual, 4) if hairpin_qual is not None else None,
        "homodimer_quality": round(homodimer_qual, 4) if homodimer_qual is not None else None,
        "heterodimer_quality": round(heterodimer_qual, 4) if heterodimer_qual is not None else None,
    }


def score_candidate(
    candidate: EvaluatedCandidate,
    params: DesignParameters,
    weights: APERWeights,
) -> EvaluatedCandidate:
    """Calculate the APER computational suitability score (0–100) for an accepted candidate.

    Quality Score = 100 * sum(w_i * s_i).
    Rejected candidates are never given a rankable APER score.
    """
    if candidate.status != "Accepted":
        candidate.aper_score = None
        candidate.criterion_scores = {}
        candidate.criterion_contributions = {}
        candidate.aper_unavailable_reason = "Candidate rejected by APER hard-constraint filtering."
        return candidate

    norm_weights = weights.normalized()
    scores = compute_criterion_scores(candidate, params)
    candidate.criterion_scores = scores

    missing_required = [
        CRITERION_LABELS.get(k, k)
        for k, w in norm_weights.items()
        if w > 0.0 and scores.get(k) is None
    ]
    if missing_required:
        candidate.aper_score = None
        candidate.criterion_contributions = {k: None for k in norm_weights}
        candidate.aper_unavailable_reason = (
            "Unavailable required quality component(s): " + ", ".join(missing_required)
        )
        return candidate

    contributions: Dict[str, Optional[float]] = {}
    total = 0.0
    for k, w in norm_weights.items():
        s_val = scores.get(k)
        if w == 0.0:
            contributions[k] = 0.0
        else:
            contrib = 100.0 * w * float(s_val)  # type: ignore[arg-type]
            contributions[k] = round(contrib, 3)
            total += contrib

    candidate.criterion_contributions = contributions
    candidate.aper_score = round(max(0.0, min(100.0, total)), 2)
    candidate.aper_unavailable_reason = None
    return candidate


def score_all_candidates(
    candidates: List[EvaluatedCandidate],
    params: DesignParameters,
    weights: APERWeights,
) -> List[EvaluatedCandidate]:
    """Score all candidates (accepted candidates receive APER scores; rejected remain unranked)."""
    for cand in candidates:
        score_candidate(cand, params, weights)
    return candidates
