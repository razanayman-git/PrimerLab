"""Biological sequence calculations: GC/AT content, reverse complement, Wallace rule, and sliding-window analysis."""

from typing import Dict, List, Tuple

from modules.config import AMBIGUOUS_IUPAC_BASES


COMPLEMENT_MAP: Dict[str, str] = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G",
    # Full IUPAC complement support
    "R": "Y",
    "Y": "R",
    "S": "S",
    "W": "W",
    "K": "M",
    "M": "K",
    "B": "V",
    "V": "B",
    "D": "H",
    "H": "D",
    "N": "N",
}


def compute_complement(sequence: str) -> str:
    """Return the DNA complement in the same orientation."""
    seq_upper = sequence.upper()
    return "".join(COMPLEMENT_MAP.get(base, "N") for base in seq_upper)


def compute_reverse_complement(sequence: str) -> str:
    """Return the 5'->3' reverse complement of a DNA sequence."""
    return compute_complement(sequence)[::-1]


def compute_gc_content(sequence: str) -> float:
    """Calculate GC% = ((G + C) / Total sequence length) * 100."""
    if not sequence:
        return 0.0
    seq_upper = sequence.upper()
    gc_count = seq_upper.count("G") + seq_upper.count("C")
    return (gc_count / len(seq_upper)) * 100.0


def compute_at_content(sequence: str) -> float:
    """Calculate AT% = ((A + T) / Total sequence length) * 100."""
    if not sequence:
        return 0.0
    seq_upper = sequence.upper()
    at_count = seq_upper.count("A") + seq_upper.count("T")
    return (at_count / len(seq_upper)) * 100.0


def compute_wallace_tm(sequence: str) -> float:
    """Educational approximation: Wallace Rule Tm = 2(A + T) + 4(G + C).

    Not used as the primary design Tm (Primer3 Nearest-Neighbor is used instead).
    """
    seq_upper = sequence.upper()
    at_count = seq_upper.count("A") + seq_upper.count("T")
    gc_count = seq_upper.count("G") + seq_upper.count("C")
    return float(2 * at_count + 4 * gc_count)


def max_homopolymer_run(sequence: str) -> int:
    """Return the length of the longest consecutive identical nucleotide run."""
    if not sequence:
        return 0
    seq_upper = sequence.upper()
    max_run = 1
    current_run = 1
    for i in range(1, len(seq_upper)):
        if seq_upper[i] == seq_upper[i - 1]:
            current_run += 1
            if current_run > max_run:
                max_run = current_run
        else:
            current_run = 1
    return max_run


def has_ambiguous_bases(sequence: str) -> bool:
    """Return True if any IUPAC ambiguous nucleotide is present."""
    return any(ch in AMBIGUOUS_IUPAC_BASES for ch in sequence.upper())


def compute_sliding_window_gc(sequence: str, window_size: int = 50, step: int = 5) -> Tuple[List[int], List[float]]:
    """Compute sliding-window GC% along a DNA sequence.

    Returns 1-based center positions and GC percentages.
    """
    seq_upper = sequence.upper()
    n = len(seq_upper)
    if window_size < 5:
        raise ValueError("Sliding-window size must be at least 5 bp.")
    if window_size > n:
        raise ValueError(f"Sliding-window size ({window_size} bp) cannot exceed sequence length ({n} bp).")
    if step < 1:
        raise ValueError("Sliding-window step must be at least 1 bp.")

    positions: List[int] = []
    gc_values: List[float] = []
    for start in range(0, n - window_size + 1, step):
        sub = seq_upper[start : start + window_size]
        center_pos_1based = start + (window_size // 2) + 1
        positions.append(center_pos_1based)
        gc_values.append(round(compute_gc_content(sub), 2))
    return positions, gc_values


def nucleotide_composition_summary(sequence: str) -> Dict[str, float]:
    """Return counts and percentages for all bases in the template sequence."""
    seq_upper = sequence.upper()
    n = len(seq_upper)
    a = seq_upper.count("A")
    t = seq_upper.count("T")
    g = seq_upper.count("G")
    c = seq_upper.count("C")
    amb = sum(1 for ch in seq_upper if ch in AMBIGUOUS_IUPAC_BASES)
    return {
        "length": n,
        "A": a,
        "T": t,
        "G": g,
        "C": c,
        "Ambiguous": amb,
        "GC_percent": (g + c) / n * 100.0 if n else 0.0,
        "AT_percent": (a + t) / n * 100.0 if n else 0.0,
    }
