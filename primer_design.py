"""Primer design engine wrapping primer3-py with probe design explicitly disabled."""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import primer3

from modules.config import DesignParameters
from modules.validation import ParsedSequence


@dataclass
class RawCandidatePair:
    """Candidate primer pair returned directly by Primer3 before APER evaluation."""

    candidate_id: str
    primer3_index: int
    forward_seq: str
    reverse_seq: str
    forward_start_0: int  # 0-based inclusive start on sense strand
    forward_end_0: int    # 0-based inclusive end on sense strand
    forward_len: int
    reverse_start_0: int  # 0-based inclusive start of binding site on sense strand
    reverse_end_0: int    # 0-based inclusive end (Primer3 PRIMER_RIGHT pos) on sense strand
    reverse_len: int
    amplicon_seq: str
    primer3_product_size: int
    primer3_pair_penalty: float
    primer3_left_tm: Optional[float] = None
    primer3_right_tm: Optional[float] = None
    primer3_left_gc: Optional[float] = None
    primer3_right_gc: Optional[float] = None
    primer3_left_hairpin_th: Optional[float] = None
    primer3_right_hairpin_th: Optional[float] = None
    primer3_left_self_any_th: Optional[float] = None
    primer3_right_self_any_th: Optional[float] = None
    primer3_pair_compl_any_th: Optional[float] = None
    primer3_pair_compl_end_th: Optional[float] = None


@dataclass
class PrimerDesignResult:
    """Full output of Primer3 candidate generation including diagnostics."""

    requested_count: int
    returned_count: int
    duplicates_removed: int
    unique_count: int
    candidates: List[RawCandidatePair] = field(default_factory=list)
    left_explain: str = ""
    right_explain: str = ""
    pair_explain: str = ""
    probe_disabled_verified: bool = True
    suggestions: List[str] = field(default_factory=list)
    primer3_raw_config: Dict[str, Any] = field(default_factory=dict)


def build_primer3_configs(
    parsed_seq: ParsedSequence,
    params: DesignParameters,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build documented Primer3 seq_args and global_args dictionaries.

    Probe / internal oligo design is strictly disabled (PRIMER_PICK_INTERNAL_OLIGO = 0).
    """
    seq_args: Dict[str, Any] = {
        "SEQUENCE_ID": parsed_seq.identifier,
        "SEQUENCE_TEMPLATE": parsed_seq.sequence,
    }
    if params.target_start is not None and params.target_length is not None:
        # Primer3 SEQUENCE_TARGET expects 0-based [start, length]
        seq_args["SEQUENCE_TARGET"] = [[params.target_start - 1, params.target_length]]
    if params.excluded_start is not None and params.excluded_length is not None:
        # Primer3 SEQUENCE_EXCLUDED_REGION expects 0-based [start, length]
        seq_args["SEQUENCE_EXCLUDED_REGION"] = [[params.excluded_start - 1, params.excluded_length]]

    global_args: Dict[str, Any] = {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 0,  # Mandatory: no TaqMan / hydrolysis / internal probe
        "PRIMER_OPT_SIZE": int(params.opt_primer_len),
        "PRIMER_MIN_SIZE": int(params.min_primer_len),
        "PRIMER_MAX_SIZE": int(params.max_primer_len),
        "PRIMER_OPT_TM": float(params.opt_tm),
        "PRIMER_MIN_TM": float(params.min_tm),
        "PRIMER_MAX_TM": float(params.max_tm),
        "PRIMER_OPT_GC_PERCENT": float(params.opt_gc),
        "PRIMER_MIN_GC": float(params.min_gc),
        "PRIMER_MAX_GC": float(params.max_gc),
        "PRIMER_PRODUCT_SIZE_RANGE": [[int(params.min_amplicon_size), int(params.max_amplicon_size)]],
        "PRIMER_PRODUCT_OPT_SIZE": int(params.opt_amplicon_size),
        "PRIMER_PAIR_MAX_DIFF_TM": float(params.max_tm_diff),
        "PRIMER_MAX_POLY_X": int(params.max_homopolymer),
        "PRIMER_NUM_RETURN": int(params.num_candidates),
        "PRIMER_SALT_MONOVALENT": float(params.mv_conc),
        "PRIMER_SALT_DIVALENT": float(params.dv_conc),
        "PRIMER_DNTP_CONC": float(params.dntp_conc),
        "PRIMER_DNA_CONC": float(params.dna_conc),
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_MAX_HAIRPIN_TH": float(params.max_hairpin_tm),
        "PRIMER_MAX_SELF_ANY_TH": float(params.max_homodimer_tm),
        "PRIMER_MAX_SELF_END_TH": float(params.max_homodimer_tm),
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": float(params.max_heterodimer_tm),
        "PRIMER_PAIR_MAX_COMPL_END_TH": float(params.max_heterodimer_tm),
        "PRIMER_GC_CLAMP": int(params.gc_clamp),
        "PRIMER_EXPLAIN_FLAG": 1,
    }
    return seq_args, global_args


def _generate_no_candidate_suggestions(
    left_explain: str,
    right_explain: str,
    pair_explain: str,
    params: DesignParameters,
) -> List[str]:
    """Produce helpful, non-intrusive constraint review suggestions when Primer3 returns 0 pairs."""
    suggestions: List[str] = []
    combined = f"{left_explain} {right_explain} {pair_explain}".lower()
    if "tm" in combined or "high tm" in combined or "low tm" in combined:
        suggestions.append(
            f"Consider slightly widening the melting temperature range (currently {params.min_tm}°C–{params.max_tm}°C) "
            f"or increasing Max ΔTm (currently {params.max_tm_diff}°C)."
        )
    if "gc" in combined:
        suggestions.append(
            f"Consider adjusting the GC% range (currently {params.min_gc}%–{params.max_gc}%) "
            "or disabling/lowering the GC clamp setting."
        )
    if "product size" in combined or "no valid" in combined or not suggestions:
        suggestions.append(
            f"Verify that the amplicon size window ({params.min_amplicon_size}–{params.max_amplicon_size} bp) "
            "and primer length range fit the local GC profile of your template."
        )
    if "hairpin" in combined or "self" in combined or "compl" in combined:
        suggestions.append(
            "Thermodynamic secondary-structure thresholds may be strict for this sequence; review hairpin/dimer Tm limits in Advanced Settings."
        )
    return suggestions


def run_primer3_design(parsed_seq: ParsedSequence, params: DesignParameters) -> PrimerDesignResult:
    """Execute Primer3 candidate primer-pair generation without probe design."""
    seq_args, global_args = build_primer3_configs(parsed_seq, params)

    # Verify probe design is strictly disabled
    assert global_args["PRIMER_PICK_INTERNAL_OLIGO"] == 0

    raw = primer3.bindings.design_primers(seq_args, global_args)

    returned_count = int(raw.get("PRIMER_PAIR_NUM_RETURNED", 0))
    left_explain = str(raw.get("PRIMER_LEFT_EXPLAIN", ""))
    right_explain = str(raw.get("PRIMER_RIGHT_EXPLAIN", ""))
    pair_explain = str(raw.get("PRIMER_PAIR_EXPLAIN", ""))

    # Guard: ensure no internal oligo / probe sequences were designed
    probe_seq_keys = [k for k in raw.keys() if k.startswith("PRIMER_INTERNAL_") and k.endswith("_SEQUENCE")]
    probe_disabled_verified = int(raw.get("PRIMER_INTERNAL_NUM_RETURNED", 0)) == 0 and len(probe_seq_keys) == 0

    unique_candidates: List[RawCandidatePair] = []
    seen_keys = set()
    duplicates_removed = 0

    template = parsed_seq.sequence

    for i in range(returned_count):
        fwd_seq = str(raw[f"PRIMER_LEFT_{i}_SEQUENCE"]).upper()
        rev_seq = str(raw[f"PRIMER_RIGHT_{i}_SEQUENCE"]).upper()
        left_pos, left_len = raw[f"PRIMER_LEFT_{i}"]
        right_pos, right_len = raw[f"PRIMER_RIGHT_{i}"]

        # Primer3 coordinate convention:
        # left_pos is 0-based start of forward primer; spans [left_pos, left_pos + left_len - 1]
        # right_pos is 0-based rightmost (3' on template sense strand) coordinate of reverse primer;
        # spans [right_pos - right_len + 1, right_pos]
        fwd_start_0 = int(left_pos)
        fwd_len = int(left_len)
        fwd_end_0 = fwd_start_0 + fwd_len - 1

        rev_end_0 = int(right_pos)
        rev_len = int(right_len)
        rev_start_0 = rev_end_0 - rev_len + 1

        dedup_key = (fwd_seq, rev_seq, fwd_start_0, rev_end_0)
        if dedup_key in seen_keys:
            duplicates_removed += 1
            continue
        seen_keys.add(dedup_key)

        amplicon_seq = template[fwd_start_0 : rev_end_0 + 1] if (0 <= fwd_start_0 <= rev_end_0 < len(template)) else ""
        product_size = int(raw[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"])
        pair_penalty = float(raw[f"PRIMER_PAIR_{i}_PENALTY"])

        candidate = RawCandidatePair(
            candidate_id=f"CAND-{len(unique_candidates) + 1:03d}",
            primer3_index=i,
            forward_seq=fwd_seq,
            reverse_seq=rev_seq,
            forward_start_0=fwd_start_0,
            forward_end_0=fwd_end_0,
            forward_len=fwd_len,
            reverse_start_0=rev_start_0,
            reverse_end_0=rev_end_0,
            reverse_len=rev_len,
            amplicon_seq=amplicon_seq,
            primer3_product_size=product_size,
            primer3_pair_penalty=pair_penalty,
            primer3_left_tm=float(raw[f"PRIMER_LEFT_{i}_TM"]) if f"PRIMER_LEFT_{i}_TM" in raw else None,
            primer3_right_tm=float(raw[f"PRIMER_RIGHT_{i}_TM"]) if f"PRIMER_RIGHT_{i}_TM" in raw else None,
            primer3_left_gc=float(raw[f"PRIMER_LEFT_{i}_GC_PERCENT"]) if f"PRIMER_LEFT_{i}_GC_PERCENT" in raw else None,
            primer3_right_gc=float(raw[f"PRIMER_RIGHT_{i}_GC_PERCENT"]) if f"PRIMER_RIGHT_{i}_GC_PERCENT" in raw else None,
            primer3_left_hairpin_th=float(raw[f"PRIMER_LEFT_{i}_HAIRPIN_TH"]) if f"PRIMER_LEFT_{i}_HAIRPIN_TH" in raw else None,
            primer3_right_hairpin_th=float(raw[f"PRIMER_RIGHT_{i}_HAIRPIN_TH"]) if f"PRIMER_RIGHT_{i}_HAIRPIN_TH" in raw else None,
            primer3_left_self_any_th=float(raw[f"PRIMER_LEFT_{i}_SELF_ANY_TH"]) if f"PRIMER_LEFT_{i}_SELF_ANY_TH" in raw else None,
            primer3_right_self_any_th=float(raw[f"PRIMER_RIGHT_{i}_SELF_ANY_TH"]) if f"PRIMER_RIGHT_{i}_SELF_ANY_TH" in raw else None,
            primer3_pair_compl_any_th=float(raw[f"PRIMER_PAIR_{i}_COMPL_ANY_TH"]) if f"PRIMER_PAIR_{i}_COMPL_ANY_TH" in raw else None,
            primer3_pair_compl_end_th=float(raw[f"PRIMER_PAIR_{i}_COMPL_END_TH"]) if f"PRIMER_PAIR_{i}_COMPL_END_TH" in raw else None,
        )
        unique_candidates.append(candidate)

    suggestions: List[str] = []
    if returned_count == 0:
        suggestions = _generate_no_candidate_suggestions(left_explain, right_explain, pair_explain, params)

    return PrimerDesignResult(
        requested_count=params.num_candidates,
        returned_count=returned_count,
        duplicates_removed=duplicates_removed,
        unique_count=len(unique_candidates),
        candidates=unique_candidates,
        left_explain=left_explain,
        right_explain=right_explain,
        pair_explain=pair_explain,
        probe_disabled_verified=probe_disabled_verified,
        suggestions=suggestions,
        primer3_raw_config=global_args,
    )
