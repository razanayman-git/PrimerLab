"""APER Stage 2: Scientific property extraction for Primer3 candidate primer pairs."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional

from modules.config import DesignParameters
from modules.primer_design import RawCandidatePair
from modules.sequence_analysis import (
    compute_gc_content,
    compute_reverse_complement,
    has_ambiguous_bases,
    max_homopolymer_run,
)
from modules.specificity import LocalSpecificityResult, check_local_template_specificity
from modules.thermodynamics import (
    ThermoStructureResult,
    analyze_hairpin,
    analyze_heterodimer,
    analyze_homodimer,
    calculate_nearest_neighbor_tm,
    calculate_wallace_approximation,
)


@dataclass
class EvaluatedCandidate:
    """Complete scientific profile, evaluation status, and scoring metrics for a candidate primer pair."""

    candidate_id: str
    primer3_index: int
    forward_seq: str
    reverse_seq: str
    amplicon_seq: str

    # Coordinates (both 0-based internal and 1-based user-facing inclusive)
    forward_start_0: int
    forward_end_0: int
    forward_start_1: int
    forward_end_1: int
    forward_len: int

    reverse_start_0: int
    reverse_end_0: int
    reverse_start_1: int
    reverse_end_1: int
    reverse_len: int

    amplicon_len: int
    primer3_product_size: int

    # Sequence & Nearest-Neighbor properties
    forward_tm: Optional[float]
    reverse_tm: Optional[float]
    delta_tm: Optional[float]
    forward_wallace_tm: float
    reverse_wallace_tm: float
    forward_gc: float
    reverse_gc: float
    forward_homopolymer: int
    reverse_homopolymer: int
    max_homopolymer: int
    forward_has_ambiguous: bool
    reverse_has_ambiguous: bool

    # Orientation & coordinate consistency checks
    forward_template_match: bool
    reverse_template_match: bool
    valid_orientation: bool

    # Thermodynamic secondary structures (Primer3)
    forward_hairpin: ThermoStructureResult
    reverse_hairpin: ThermoStructureResult
    forward_homodimer: ThermoStructureResult
    reverse_homodimer: ThermoStructureResult
    heterodimer: ThermoStructureResult

    # Local specificity
    specificity: LocalSpecificityResult

    # Native Primer3 penalty
    primer3_pair_penalty: float

    # APER Stage 3 & 4: Filtering results
    status: str = "Pending"  # "Accepted" or "Rejected"
    rejection_categories: List[str] = field(default_factory=list)
    rejection_reasons: List[str] = field(default_factory=list)
    advisory_warnings: List[str] = field(default_factory=list)

    # APER Stage 5 / Scoring & Ranking
    aper_score: Optional[float] = None
    criterion_scores: Dict[str, Optional[float]] = field(default_factory=dict)
    criterion_contributions: Dict[str, Optional[float]] = field(default_factory=dict)
    aper_unavailable_reason: Optional[str] = None
    rank: Optional[int] = None


def evaluate_candidate(
    raw: RawCandidatePair,
    template_seq: str,
    params: DesignParameters,
) -> EvaluatedCandidate:
    """Extract all sequence, thermodynamic, coordinate, and local specificity properties."""
    template = template_seq.upper()
    fwd = raw.forward_seq.upper()
    rev = raw.reverse_seq.upper()

    fwd_amb = has_ambiguous_bases(fwd)
    rev_amb = has_ambiguous_bases(rev)

    fwd_tm = calculate_nearest_neighbor_tm(
        fwd,
        mv_conc=params.mv_conc,
        dv_conc=params.dv_conc,
        dntp_conc=params.dntp_conc,
        dna_conc=params.dna_conc,
    )
    rev_tm = calculate_nearest_neighbor_tm(
        rev,
        mv_conc=params.mv_conc,
        dv_conc=params.dv_conc,
        dntp_conc=params.dntp_conc,
        dna_conc=params.dna_conc,
    )
    delta_tm = abs(fwd_tm - rev_tm) if (fwd_tm is not None and rev_tm is not None) else None

    fwd_wallace = calculate_wallace_approximation(fwd)
    rev_wallace = calculate_wallace_approximation(rev)

    fwd_gc = compute_gc_content(fwd)
    rev_gc = compute_gc_content(rev)

    fwd_poly = max_homopolymer_run(fwd)
    rev_poly = max_homopolymer_run(rev)

    # Coordinate and strand orientation verification
    t_len = len(template)
    coords_in_bounds = (
        0 <= raw.forward_start_0 <= raw.forward_end_0 < t_len
        and 0 <= raw.reverse_start_0 <= raw.reverse_end_0 < t_len
    )
    fwd_match = False
    rev_match = False
    if coords_in_bounds:
        fwd_slice = template[raw.forward_start_0 : raw.forward_end_0 + 1]
        rev_slice = template[raw.reverse_start_0 : raw.reverse_end_0 + 1]
        fwd_match = fwd_slice == fwd
        rev_match = rev_slice == compute_reverse_complement(rev)

    valid_orientation = (
        coords_in_bounds
        and raw.forward_start_0 < raw.reverse_start_0
        and raw.forward_end_0 < raw.reverse_end_0
    )
    amplicon_len = (raw.reverse_end_0 - raw.forward_start_0 + 1) if valid_orientation else 0
    amplicon_seq = template[raw.forward_start_0 : raw.reverse_end_0 + 1] if valid_orientation else ""

    # Thermodynamic secondary structure evaluation via Primer3
    fwd_hairpin = analyze_hairpin(fwd, params)
    rev_hairpin = analyze_hairpin(rev, params)
    fwd_homodimer = analyze_homodimer(fwd, params)
    rev_homodimer = analyze_homodimer(rev, params)
    heterodimer = analyze_heterodimer(fwd, rev, params)

    # Local template exact-match check
    specificity = check_local_template_specificity(
        template_seq=template,
        forward_seq=fwd,
        reverse_seq=rev,
        intended_fwd_start_0=raw.forward_start_0,
        intended_rev_end_0=raw.reverse_end_0,
    )

    return EvaluatedCandidate(
        candidate_id=raw.candidate_id,
        primer3_index=raw.primer3_index,
        forward_seq=fwd,
        reverse_seq=rev,
        amplicon_seq=amplicon_seq,
        forward_start_0=raw.forward_start_0,
        forward_end_0=raw.forward_end_0,
        forward_start_1=raw.forward_start_0 + 1,
        forward_end_1=raw.forward_end_0 + 1,
        forward_len=len(fwd),
        reverse_start_0=raw.reverse_start_0,
        reverse_end_0=raw.reverse_end_0,
        reverse_start_1=raw.reverse_start_0 + 1,
        reverse_end_1=raw.reverse_end_0 + 1,
        reverse_len=len(rev),
        amplicon_len=amplicon_len,
        primer3_product_size=raw.primer3_product_size,
        forward_tm=round(fwd_tm, 2) if fwd_tm is not None else None,
        reverse_tm=round(rev_tm, 2) if rev_tm is not None else None,
        delta_tm=round(delta_tm, 2) if delta_tm is not None else None,
        forward_wallace_tm=round(fwd_wallace, 1),
        reverse_wallace_tm=round(rev_wallace, 1),
        forward_gc=round(fwd_gc, 2),
        reverse_gc=round(rev_gc, 2),
        forward_homopolymer=fwd_poly,
        reverse_homopolymer=rev_poly,
        max_homopolymer=max(fwd_poly, rev_poly),
        forward_has_ambiguous=fwd_amb,
        reverse_has_ambiguous=rev_amb,
        forward_template_match=fwd_match,
        reverse_template_match=rev_match,
        valid_orientation=valid_orientation,
        forward_hairpin=fwd_hairpin,
        reverse_hairpin=rev_hairpin,
        forward_homodimer=fwd_homodimer,
        reverse_homodimer=rev_homodimer,
        heterodimer=heterodimer,
        specificity=specificity,
        primer3_pair_penalty=round(raw.primer3_pair_penalty, 4),
    )


def evaluate_all_candidates(
    candidates: List[RawCandidatePair],
    template_seq: str,
    params: DesignParameters,
) -> List[EvaluatedCandidate]:
    """Evaluate all unique candidates returned by Primer3."""
    return [evaluate_candidate(cand, template_seq, params) for cand in candidates]
