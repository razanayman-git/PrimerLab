"""Deterministic, rule-based explainable recommendation engine for Rank 1 vs alternatives."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional

from modules.config import APERWeights, CRITERION_LABELS, DesignParameters
from modules.primer_evaluation import EvaluatedCandidate
from modules.primer_ranking import RankingMode


@dataclass
class CriterionBreakdownRow:
    """Mathematical breakdown row for explainability table and horizontal contribution chart."""

    criterion_key: str
    criterion_label: str
    raw_value: str
    normalized_score: Optional[float]
    weight_percent: float
    weighted_contribution: Optional[float]


@dataclass
class RecommendationExplanation:
    """Data-grounded explanation for the highest-ranked primer pair and Rank 2 comparison."""

    recommended_candidate: EvaluatedCandidate
    ranking_mode: RankingMode
    summary_paragraph: str
    bullet_points: List[str] = field(default_factory=list)
    comparison_with_rank2: Optional[str] = None
    breakdown_rows: List[CriterionBreakdownRow] = field(default_factory=list)
    warnings_note: str = ""


def _format_raw_value(candidate: EvaluatedCandidate, key: str) -> str:
    if key == "tm_suitability":
        return f"Fwd {candidate.forward_tm:.2f}°C / Rev {candidate.reverse_tm:.2f}°C"
    if key == "tm_compatibility":
        return f"ΔTm = {candidate.delta_tm:.2f}°C"
    if key == "gc_suitability":
        return f"Fwd {candidate.forward_gc:.1f}% / Rev {candidate.reverse_gc:.1f}%"
    if key == "amplicon_suitability":
        return f"{candidate.amplicon_len} bp"
    if key == "hairpin_quality":
        f_txt = f"{candidate.forward_hairpin.tm_c:.1f}°C" if candidate.forward_hairpin.structure_found else "None"
        r_txt = f"{candidate.reverse_hairpin.tm_c:.1f}°C" if candidate.reverse_hairpin.structure_found else "None"
        return f"Fwd {f_txt} / Rev {r_txt}"
    if key == "homodimer_quality":
        f_txt = f"{candidate.forward_homodimer.tm_c:.1f}°C" if candidate.forward_homodimer.structure_found else "None"
        r_txt = f"{candidate.reverse_homodimer.tm_c:.1f}°C" if candidate.reverse_homodimer.structure_found else "None"
        return f"Fwd {f_txt} / Rev {r_txt}"
    if key == "heterodimer_quality":
        return f"{candidate.heterodimer.tm_c:.1f}°C" if candidate.heterodimer.structure_found else "None"
    return "N/A"


def build_breakdown_rows(
    candidate: EvaluatedCandidate,
    weights: APERWeights,
) -> List[CriterionBreakdownRow]:
    """Create inspectable criterion-by-criterion mathematical breakdown for a candidate."""
    norm_w = weights.normalized()
    rows: List[CriterionBreakdownRow] = []
    for key, w in norm_w.items():
        rows.append(
            CriterionBreakdownRow(
                criterion_key=key,
                criterion_label=CRITERION_LABELS.get(key, key),
                raw_value=_format_raw_value(candidate, key),
                normalized_score=candidate.criterion_scores.get(key),
                weight_percent=round(w * 100.0, 2),
                weighted_contribution=candidate.criterion_contributions.get(key),
            )
        )
    return rows


def generate_recommendation_explanation(
    ranked_candidates: List[EvaluatedCandidate],
    params: DesignParameters,
    weights: APERWeights,
    ranking_mode: RankingMode,
) -> Optional[RecommendationExplanation]:
    """Generate a deterministic, factual scientific explanation for Rank 1 using real values."""
    if not ranked_candidates:
        return None

    best = ranked_candidates[0]
    mode_label = (
        "Native Primer3 Penalty (lowest penalty)"
        if ranking_mode == "primer3"
        else "APER Weighted Suitability Score (highest score)"
    )

    aper_txt = f"{best.aper_score:.2f}/100" if best.aper_score is not None else "Unavailable"
    hp_f = f"{best.forward_hairpin.tm_c:.1f}°C" if best.forward_hairpin.structure_found else "no predicted hairpin"
    hp_r = f"{best.reverse_hairpin.tm_c:.1f}°C" if best.reverse_hairpin.structure_found else "no predicted hairpin"
    hd_f = f"{best.forward_homodimer.tm_c:.1f}°C" if best.forward_homodimer.structure_found else "no predicted homodimer"
    hd_r = f"{best.reverse_homodimer.tm_c:.1f}°C" if best.reverse_homodimer.structure_found else "no predicted homodimer"
    het = (
        f"Tm = {best.heterodimer.tm_c:.1f}°C (ΔG = {best.heterodimer.dg_kcal_mol:.2f} kcal/mol)"
        if best.heterodimer.structure_found
        else "no predicted heterodimer"
    )

    summary_paragraph = (
        f"Candidate {best.candidate_id} achieved Rank 1 among {len(ranked_candidates)} accepted candidate pair(s) "
        f"under {mode_label} (Primer3 penalty = {best.primer3_pair_penalty:.4f}, APER computational score = {aper_txt}). "
        f"Both primers satisfy length ({best.forward_len} bp and {best.reverse_len} bp within {params.min_primer_len}–{params.max_primer_len} bp) "
        f"and GC-content ({best.forward_gc:.1f}% and {best.reverse_gc:.1f}% within {params.min_gc:.0f}%–{params.max_gc:.0f}%) constraints. "
        f"Their Nearest-Neighbor melting temperatures are {best.forward_tm:.2f}°C and {best.reverse_tm:.2f}°C "
        f"(ΔTm = {best.delta_tm:.2f}°C ≤ {params.max_tm_diff:.1f}°C), generating a {best.amplicon_len} bp amplicon "
        f"within the configured {params.min_amplicon_size}–{params.max_amplicon_size} bp target range. "
        f"All evaluated thermodynamic secondary structures remain within configured thresholds. "
        "This pair is recommended for genome-wide specificity checking (e.g., NCBI Primer-BLAST) and laboratory validation."
    )

    bullets = [
        f"Primer lengths: Forward = {best.forward_len} bp, Reverse = {best.reverse_len} bp (configured range: {params.min_primer_len}–{params.max_primer_len} bp).",
        f"Melting temperatures (Nearest-Neighbor): Forward = {best.forward_tm:.2f}°C, Reverse = {best.reverse_tm:.2f}°C (optimal target: {params.opt_tm:.1f}°C).",
        f"Tm compatibility: ΔTm = {best.delta_tm:.2f}°C (configured maximum: {params.max_tm_diff:.1f}°C).",
        f"GC content: Forward = {best.forward_gc:.1f}%, Reverse = {best.reverse_gc:.1f}% (configured range: {params.min_gc:.1f}%–{params.max_gc:.1f}%; custom target: {params.opt_gc:.1f}%).",
        f"Amplicon size: {best.amplicon_len} bp spanning template bases {best.forward_start_1}–{best.reverse_end_1} (1-based; configured: {params.min_amplicon_size}–{params.max_amplicon_size} bp).",
        f"Hairpin evaluation (limit ≤ {params.max_hairpin_tm:.1f}°C): Forward {hp_f}; Reverse {hp_r}.",
        f"Homodimer evaluation (limit ≤ {params.max_homodimer_tm:.1f}°C): Forward {hd_f}; Reverse {hd_r}.",
        f"Heterodimer evaluation (limit ≤ {params.max_heterodimer_tm:.1f}°C): {het}.",
        f"Ranking metric: Primer3 pair penalty = {best.primer3_pair_penalty:.4f}; APER computational suitability score = {aper_txt}.",
    ]

    if best.advisory_warnings:
        warnings_note = " | ".join(best.advisory_warnings)
        bullets.append(f"Advisory notices: {warnings_note}")
    else:
        warnings_note = "No local template warnings detected; external genome-wide specificity verification and experimental wet-lab validation remain required."
        bullets.append(warnings_note)

    # Comparison with Rank 2 (strictly factual, never claiming superiority where Rank 2 is better)
    comparison: Optional[str] = None
    if len(ranked_candidates) >= 2:
        second = ranked_candidates[1]
        if ranking_mode == "primer3":
            diff_pen = second.primer3_pair_penalty - best.primer3_pair_penalty
            if abs(diff_pen) < 1e-9:
                comparison = (
                    f"Rank 1 ({best.candidate_id}) and Rank 2 ({second.candidate_id}) tied on Primer3 pair penalty "
                    f"({best.primer3_pair_penalty:.4f}); deterministic tie-breaking favored {best.candidate_id} "
                    f"(APER score {aper_txt} vs {f'{second.aper_score:.2f}' if second.aper_score is not None else 'N/A'}, then candidate ID)."
                )
            else:
                comparison = (
                    f"Rank 1 ({best.candidate_id}) outperformed Rank 2 ({second.candidate_id}) by having a lower Primer3 pair penalty "
                    f"({best.primer3_pair_penalty:.4f} vs {second.primer3_pair_penalty:.4f}, difference = {diff_pen:.4f})."
                )
        else:
            s1 = best.aper_score
            s2 = second.aper_score
            if s1 is not None and s2 is not None:
                diff_s = s1 - s2
                if abs(diff_s) < 1e-9:
                    comparison = (
                        f"Rank 1 ({best.candidate_id}) and Rank 2 ({second.candidate_id}) tied on APER score ({s1:.2f}/100); "
                        f"the Primer3 pair penalty tie-breaker selected {best.candidate_id} "
                        f"({best.primer3_pair_penalty:.4f} vs {second.primer3_pair_penalty:.4f})."
                    )
                else:
                    # Identify criteria where Rank 1 gained an advantage and note any where Rank 2 scored higher
                    advantages: List[str] = []
                    tradeoffs: List[str] = []
                    for key, label in CRITERION_LABELS.items():
                        c1 = best.criterion_contributions.get(key)
                        c2 = second.criterion_contributions.get(key)
                        if c1 is not None and c2 is not None:
                            delta_c = c1 - c2
                            if delta_c > 0.05:
                                advantages.append(f"{label} (+{delta_c:.2f} pts)")
                            elif delta_c < -0.05:
                                tradeoffs.append(f"{label} ({delta_c:.2f} pts)")
                    adv_txt = "; ".join(advantages[:3]) if advantages else "marginal cumulative differences"
                    trd_txt = (
                        f" Note that Rank 2 scored higher on: {'; '.join(tradeoffs[:2])}."
                        if tradeoffs
                        else ""
                    )
                    comparison = (
                        f"Rank 1 ({best.candidate_id}, APER = {s1:.2f}/100) outscored Rank 2 ({second.candidate_id}, APER = {s2:.2f}/100) "
                        f"by +{diff_s:.2f} points, primarily driven by {adv_txt}.{trd_txt}"
                    )

        # Add explicit raw property comparison snippet
        comparison += (
            f" Key metrics — Rank 1: ΔTm={best.delta_tm:.2f}°C, Amplicon={best.amplicon_len} bp, Penalty={best.primer3_pair_penalty:.4f}; "
            f"Rank 2: ΔTm={second.delta_tm:.2f}°C, Amplicon={second.amplicon_len} bp, Penalty={second.primer3_pair_penalty:.4f}."
        )

    breakdown_rows = build_breakdown_rows(best, weights)

    return RecommendationExplanation(
        recommended_candidate=best,
        ranking_mode=ranking_mode,
        summary_paragraph=summary_paragraph,
        bullet_points=bullets,
        comparison_with_rank2=comparison,
        breakdown_rows=breakdown_rows,
        warnings_note=warnings_note,
    )
