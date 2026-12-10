"""APER Stages 3 & 4: Hard-constraint filtering, rejection tracking, and advisory classification."""

from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional

from modules.config import DesignParameters
from modules.primer_evaluation import EvaluatedCandidate


@dataclass
class FilteringSummary:
    """Quantitative summary of Primer3 generation and APER hard-constraint filtering."""

    requested_count: int
    returned_count: int
    duplicates_removed: int
    evaluated_count: int
    accepted_count: int
    rejected_count: int
    acceptance_rate: Optional[float]  # Percentage over evaluated_count, None if evaluated_count == 0
    rejection_rate: Optional[float]   # Percentage over evaluated_count, None if evaluated_count == 0
    rejection_reason_counts: Dict[str, int] = field(default_factory=dict)
    total_rejection_events: int = 0


def _add_failure(candidate: EvaluatedCandidate, category: str, detail: str) -> None:
    if category not in candidate.rejection_categories:
        candidate.rejection_categories.append(category)
    candidate.rejection_reasons.append(detail)


def filter_candidate(candidate: EvaluatedCandidate, params: DesignParameters) -> EvaluatedCandidate:
    """Apply all mandatory biological and thermodynamic hard constraints to a single candidate.

    Never short-circuits: every violated constraint is recorded.
    Advisory warnings are tracked separately from mandatory rejection reasons.
    """
    candidate.rejection_categories = []
    candidate.rejection_reasons = []
    candidate.advisory_warnings = []

    # 1. Ambiguous bases in primers
    if candidate.forward_has_ambiguous:
        _add_failure(
            candidate,
            "Ambiguous nucleotides",
            f"Forward primer ({candidate.forward_seq}) contains ambiguous IUPAC nucleotide(s).",
        )
    if candidate.reverse_has_ambiguous:
        _add_failure(
            candidate,
            "Ambiguous nucleotides",
            f"Reverse primer ({candidate.reverse_seq}) contains ambiguous IUPAC nucleotide(s).",
        )

    # 2. Binding orientation & coordinate consistency
    if not candidate.valid_orientation:
        _add_failure(
            candidate,
            "Binding orientation / coordinates",
            f"Invalid primer orientation or out-of-bounds coordinates "
            f"(Fwd {candidate.forward_start_1}–{candidate.forward_end_1}, "
            f"Rev {candidate.reverse_start_1}–{candidate.reverse_end_1}).",
        )
    if not candidate.forward_template_match:
        _add_failure(
            candidate,
            "Binding orientation / coordinates",
            "Forward primer sequence does not match the template sense strand at its reported coordinates.",
        )
    if not candidate.reverse_template_match:
        _add_failure(
            candidate,
            "Binding orientation / coordinates",
            "Reverse primer sequence does not match the antisense (reverse-complement) template at its reported coordinates.",
        )
    if candidate.valid_orientation and candidate.primer3_product_size > 0:
        if candidate.amplicon_len != candidate.primer3_product_size:
            _add_failure(
                candidate,
                "Binding orientation / coordinates",
                f"Coordinate-derived amplicon length ({candidate.amplicon_len} bp) disagrees with Primer3 product size ({candidate.primer3_product_size} bp).",
            )

    # 3. Primer length constraints
    if not (params.min_primer_len <= candidate.forward_len <= params.max_primer_len):
        _add_failure(
            candidate,
            "Primer length out of range",
            f"Forward primer length ({candidate.forward_len} bp) is outside [{params.min_primer_len}, {params.max_primer_len}] bp.",
        )
    if not (params.min_primer_len <= candidate.reverse_len <= params.max_primer_len):
        _add_failure(
            candidate,
            "Primer length out of range",
            f"Reverse primer length ({candidate.reverse_len} bp) is outside [{params.min_primer_len}, {params.max_primer_len}] bp.",
        )

    # 4. Melting temperature (Tm) constraints
    if candidate.forward_tm is None:
        _add_failure(
            candidate,
            "Tm out of range",
            "Forward primer Tm could not be computed.",
        )
    elif not (params.min_tm <= candidate.forward_tm <= params.max_tm):
        _add_failure(
            candidate,
            "Tm out of range",
            f"Forward Tm ({candidate.forward_tm:.2f}°C) is outside [{params.min_tm:.1f}, {params.max_tm:.1f}]°C.",
        )

    if candidate.reverse_tm is None:
        _add_failure(
            candidate,
            "Tm out of range",
            "Reverse primer Tm could not be computed.",
        )
    elif not (params.min_tm <= candidate.reverse_tm <= params.max_tm):
        _add_failure(
            candidate,
            "Tm out of range",
            f"Reverse Tm ({candidate.reverse_tm:.2f}°C) is outside [{params.min_tm:.1f}, {params.max_tm:.1f}]°C.",
        )

    # 5. Pair ΔTm constraint
    if candidate.delta_tm is None:
        _add_failure(
            candidate,
            "ΔTm exceeds limit",
            "Pair ΔTm could not be computed.",
        )
    elif candidate.delta_tm > params.max_tm_diff:
        _add_failure(
            candidate,
            "ΔTm exceeds limit",
            f"ΔTm ({candidate.delta_tm:.2f}°C) exceeds maximum permitted difference ({params.max_tm_diff:.1f}°C).",
        )

    # 6. GC content constraints
    if not (params.min_gc <= candidate.forward_gc <= params.max_gc):
        _add_failure(
            candidate,
            "GC% out of range",
            f"Forward GC% ({candidate.forward_gc:.2f}%) is outside [{params.min_gc:.1f}, {params.max_gc:.1f}]%.",
        )
    if not (params.min_gc <= candidate.reverse_gc <= params.max_gc):
        _add_failure(
            candidate,
            "GC% out of range",
            f"Reverse GC% ({candidate.reverse_gc:.2f}%) is outside [{params.min_gc:.1f}, {params.max_gc:.1f}]%.",
        )

    # 7. Amplicon size constraints
    if not (params.min_amplicon_size <= candidate.amplicon_len <= params.max_amplicon_size):
        _add_failure(
            candidate,
            "Amplicon size out of range",
            f"Amplicon size ({candidate.amplicon_len} bp) is outside [{params.min_amplicon_size}, {params.max_amplicon_size}] bp.",
        )

    # 8. Homopolymer run constraint
    if candidate.forward_homopolymer > params.max_homopolymer:
        _add_failure(
            candidate,
            "Homopolymer limit exceeded",
            f"Forward primer has a homopolymer run of {candidate.forward_homopolymer} bases (max {params.max_homopolymer}).",
        )
    if candidate.reverse_homopolymer > params.max_homopolymer:
        _add_failure(
            candidate,
            "Homopolymer limit exceeded",
            f"Reverse primer has a homopolymer run of {candidate.reverse_homopolymer} bases (max {params.max_homopolymer}).",
        )

    # 9. Optional GC clamp constraint
    if params.gc_clamp > 0:
        fwd_3p_gc = candidate.forward_seq[-params.gc_clamp :]
        rev_3p_gc = candidate.reverse_seq[-params.gc_clamp :]
        if any(b not in ("G", "C") for b in fwd_3p_gc):
            _add_failure(
                candidate,
                "GC clamp unmet",
                f"Forward primer 3' end ({candidate.forward_seq[-5:]}) does not satisfy GC clamp = {params.gc_clamp}.",
            )
        if any(b not in ("G", "C") for b in rev_3p_gc):
            _add_failure(
                candidate,
                "GC clamp unmet",
                f"Reverse primer 3' end ({candidate.reverse_seq[-5:]}) does not satisfy GC clamp = {params.gc_clamp}.",
            )

    # 10. Thermodynamic secondary-structure thresholds
    if candidate.forward_hairpin.structure_found and candidate.forward_hairpin.tm_c > params.max_hairpin_tm:
        _add_failure(
            candidate,
            "Hairpin limit exceeded",
            f"Forward hairpin Tm ({candidate.forward_hairpin.tm_c:.2f}°C) exceeds threshold ({params.max_hairpin_tm:.1f}°C).",
        )
    if candidate.reverse_hairpin.structure_found and candidate.reverse_hairpin.tm_c > params.max_hairpin_tm:
        _add_failure(
            candidate,
            "Hairpin limit exceeded",
            f"Reverse hairpin Tm ({candidate.reverse_hairpin.tm_c:.2f}°C) exceeds threshold ({params.max_hairpin_tm:.1f}°C).",
        )

    if candidate.forward_homodimer.structure_found and candidate.forward_homodimer.tm_c > params.max_homodimer_tm:
        _add_failure(
            candidate,
            "Homodimer limit exceeded",
            f"Forward homodimer Tm ({candidate.forward_homodimer.tm_c:.2f}°C) exceeds threshold ({params.max_homodimer_tm:.1f}°C).",
        )
    if candidate.reverse_homodimer.structure_found and candidate.reverse_homodimer.tm_c > params.max_homodimer_tm:
        _add_failure(
            candidate,
            "Homodimer limit exceeded",
            f"Reverse homodimer Tm ({candidate.reverse_homodimer.tm_c:.2f}°C) exceeds threshold ({params.max_homodimer_tm:.1f}°C).",
        )

    if candidate.heterodimer.structure_found and candidate.heterodimer.tm_c > params.max_heterodimer_tm:
        _add_failure(
            candidate,
            "Heterodimer limit exceeded",
            f"Heterodimer Tm ({candidate.heterodimer.tm_c:.2f}°C) exceeds threshold ({params.max_heterodimer_tm:.1f}°C).",
        )

    # Classification
    candidate.status = "Rejected" if candidate.rejection_reasons else "Accepted"

    # Advisory warnings (non-fatal scientific notices)
    if candidate.specificity.has_offtarget_in_template:
        candidate.advisory_warnings.append(candidate.specificity.summary_note)

    # 3' stability advisory (too many G/C in last 5 bases can increase non-specific mispriming)
    fwd_3_gc_count = sum(1 for b in candidate.forward_seq[-5:] if b in ("G", "C"))
    rev_3_gc_count = sum(1 for b in candidate.reverse_seq[-5:] if b in ("G", "C"))
    if fwd_3_gc_count >= 4 or rev_3_gc_count >= 4:
        candidate.advisory_warnings.append(
            f"Advisory: High 3'-end GC clamp density (Fwd last 5 bp: {fwd_3_gc_count} G/C, "
            f"Rev last 5 bp: {rev_3_gc_count} G/C), which may increase non-specific 3' mispriming risk."
        )

    # Near-threshold thermodynamic advisories
    if candidate.heterodimer.structure_found and candidate.heterodimer.tm_c <= params.max_heterodimer_tm:
        if candidate.heterodimer.tm_c >= max(0.0, params.max_heterodimer_tm - 10.0) or candidate.heterodimer.dg_kcal_mol <= -3.0:
            candidate.advisory_warnings.append(
                f"Advisory: Detectable heterodimer below cutoff (Tm={candidate.heterodimer.tm_c:.1f}°C, ΔG={candidate.heterodimer.dg_kcal_mol:.2f} kcal/mol)."
            )

    return candidate


def apply_hard_constraints(
    candidates: List[EvaluatedCandidate],
    params: DesignParameters,
    requested_count: int,
    returned_count: int,
    duplicates_removed: int,
) -> FilteringSummary:
    """Filter all unique candidates and compute exact APER filtering counts and percentages."""
    reason_counter: Counter = Counter()
    accepted_count = 0
    rejected_count = 0

    for cand in candidates:
        filter_candidate(cand, params)
        if cand.status == "Accepted":
            accepted_count += 1
        else:
            rejected_count += 1
            for cat in cand.rejection_categories:
                reason_counter[cat] += 1

    evaluated_count = len(candidates)
    if evaluated_count > 0:
        acceptance_rate = round((accepted_count / evaluated_count) * 100.0, 2)
        rejection_rate = round((rejected_count / evaluated_count) * 100.0, 2)
    else:
        acceptance_rate = None
        rejection_rate = None

    return FilteringSummary(
        requested_count=requested_count,
        returned_count=returned_count,
        duplicates_removed=duplicates_removed,
        evaluated_count=evaluated_count,
        accepted_count=accepted_count,
        rejected_count=rejected_count,
        acceptance_rate=acceptance_rate,
        rejection_rate=rejection_rate,
        rejection_reason_counts=dict(reason_counter),
        total_rejection_events=sum(reason_counter.values()),
    )
