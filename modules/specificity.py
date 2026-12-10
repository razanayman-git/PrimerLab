"""Local template specificity check (exact forward/reverse binding sites and alternative amplicons)."""

from dataclasses import dataclass, field
from typing import List, Tuple

from modules.sequence_analysis import compute_reverse_complement


@dataclass
class LocalSpecificityResult:
    """Exact-match local binding analysis within the submitted DNA template only."""

    forward_match_positions_0: List[int] = field(default_factory=list)
    reverse_match_positions_0: List[int] = field(default_factory=list)
    forward_match_count: int = 0
    reverse_match_count: int = 0
    alternative_amplicons: List[Tuple[int, int, int]] = field(default_factory=list)  # (fwd_start_0, rev_end_0, length)
    has_offtarget_in_template: bool = False
    summary_note: str = ""


def _find_all_occurrences(haystack: str, needle: str) -> List[int]:
    """Return all 0-based start positions of exact needle matches in haystack (including overlaps)."""
    if not needle or not haystack:
        return []
    positions: List[int] = []
    start = 0
    while True:
        idx = haystack.find(needle, start)
        if idx == -1:
            break
        positions.append(idx)
        start = idx + 1
    return positions


def check_local_template_specificity(
    template_seq: str,
    forward_seq: str,
    reverse_seq: str,
    intended_fwd_start_0: int,
    intended_rev_end_0: int,
    max_alternative_amplicon_bp: int = 5000,
) -> LocalSpecificityResult:
    """Identify exact binding sites for forward primer (sense) and reverse primer (reverse complement).

    Explicitly evaluates local template binding only; genome-wide specificity requires
    an external reference database search (such as NCBI Primer-BLAST).
    """
    template = template_seq.upper()
    fwd = forward_seq.upper()
    rev_rc = compute_reverse_complement(reverse_seq.upper())

    fwd_starts = _find_all_occurrences(template, fwd)
    rev_starts = _find_all_occurrences(template, rev_rc)  # start of rev_rc binding block on sense strand
    rev_len = len(reverse_seq)
    rev_ends = [pos + rev_len - 1 for pos in rev_starts]

    alternative_amplicons: List[Tuple[int, int, int]] = []
    for f_start in fwd_starts:
        for r_end in rev_ends:
            if r_end > f_start:
                amp_len = r_end - f_start + 1
                is_intended = (f_start == intended_fwd_start_0) and (r_end == intended_rev_end_0)
                if not is_intended and amp_len <= max_alternative_amplicon_bp:
                    alternative_amplicons.append((f_start, r_end, amp_len))

    has_multiple = len(fwd_starts) > 1 or len(rev_starts) > 1 or len(alternative_amplicons) > 0
    if has_multiple:
        note = (
            f"Advisory: Found {len(fwd_starts)} exact forward match(es) and {len(rev_starts)} exact reverse binding "
            f"match(es) within the submitted template, yielding {len(alternative_amplicons)} potential alternative "
            "exact-match amplicon(s)."
        )
    else:
        note = (
            "Unique exact match within the submitted DNA template (1 forward site, 1 reverse binding site). "
            "Genome-wide specificity still requires verification against a reference genome (e.g., NCBI Primer-BLAST)."
        )

    return LocalSpecificityResult(
        forward_match_positions_0=fwd_starts,
        reverse_match_positions_0=rev_starts,
        forward_match_count=len(fwd_starts),
        reverse_match_count=len(rev_starts),
        alternative_amplicons=alternative_amplicons,
        has_offtarget_in_template=has_multiple,
        summary_note=note,
    )
