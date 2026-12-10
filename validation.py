"""DNA sequence parsing, validation, and design parameter validation using Biopython."""

from dataclasses import dataclass, field
import io
import re
from typing import List, Optional, Tuple

from Bio import SeqIO

from modules.config import (
    AMBIGUOUS_IUPAC_BASES,
    MAX_REQUESTED_CANDIDATES,
    MAX_SEQUENCE_LENGTH,
    MIN_SEQUENCE_LENGTH,
    STANDARD_BASES,
    VALID_DNA_BASES,
    DesignParameters,
)


@dataclass
class ParsedSequence:
    """Validated DNA template record with composition metrics."""

    identifier: str
    description: str
    sequence: str
    length: int
    num_a: int
    num_t: int
    num_g: int
    num_c: int
    num_ambiguous: int
    gc_percent: float
    at_percent: float
    ambiguous_positions: List[Tuple[int, str]] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


def clean_whitespace(text: str) -> str:
    """Remove spaces, tabs, and line breaks while preserving sequence characters."""
    return re.sub(r"\s+", "", text)


def parse_fasta_or_raw(raw_text: str) -> Tuple[List[Tuple[str, str, str]], List[str]]:
    """Parse FASTA-formatted text via Biopython SeqIO or treat as a single raw DNA sequence."""
    errors: List[str] = []
    if not raw_text or not raw_text.strip():
        return [], ["Input sequence is empty. Please paste a DNA sequence, upload a FASTA file, or load the example sequence."]

    stripped = raw_text.strip()
    records: List[Tuple[str, str, str]] = []

    if stripped.startswith(">"):
        handle = io.StringIO(stripped)
        try:
            parsed = list(SeqIO.parse(handle, "fasta"))
        except Exception as exc:
            return [], [f"FASTA parsing failed: {exc}"]

        if not parsed:
            return [], ["FASTA header detected ('>'), but no valid sequence records could be parsed."]

        for idx, rec in enumerate(parsed, start=1):
            seq_str = clean_whitespace(str(rec.seq)).upper()
            rec_id = rec.id.strip() if rec.id else f"Sequence_{idx}"
            rec_desc = rec.description.strip() if rec.description else rec_id
            records.append((rec_id, rec_desc, seq_str))
    else:
        # Check if '>' appears mid-text (malformed FASTA without leading header)
        lines = stripped.splitlines()
        if any(line.strip().startswith(">") for line in lines):
            return [], [
                "Malformed FASTA input: '>' header detected after sequence lines. "
                "Ensure FASTA records start with '>' on the first line."
            ]
        seq_str = clean_whitespace(stripped).upper()
        records.append(("User_Input_Sequence", "Manual DNA sequence input", seq_str))

    return records, errors


def validate_sequence_record(
    identifier: str,
    description: str,
    sequence: str,
    min_amplicon_size: int = 70,
    max_length: int = MAX_SEQUENCE_LENGTH,
) -> Tuple[Optional[ParsedSequence], List[str]]:
    """Validate a single uppercase, whitespace-cleaned DNA sequence without modifying nucleotides."""
    errors: List[str] = []
    warnings: List[str] = []

    if not sequence:
        return None, [f"Record '{identifier}' contains no nucleotide characters."]

    invalid_found: List[Tuple[int, str]] = []
    for idx, ch in enumerate(sequence, start=1):
        if ch not in VALID_DNA_BASES:
            invalid_found.append((idx, ch))

    if invalid_found:
        unique_invalid = sorted({ch for _, ch in invalid_found})
        sample_positions = ", ".join(f"'{ch}' at pos {pos}" for pos, ch in invalid_found[:5])
        rna_hint = " (RNA uracil 'U' detected; please convert U to T for DNA templates.)" if "U" in unique_invalid else ""
        errors.append(
            f"Record '{identifier}' contains invalid non-IUPAC DNA characters: "
            f"{', '.join(unique_invalid)} (e.g., {sample_positions}). "
            f"Allowed bases: A, T, G, C and IUPAC ambiguous codes (R, Y, W, S, K, M, B, D, H, V, N).{rna_hint}"
        )
        return None, errors

    length = len(sequence)
    if length > max_length:
        errors.append(
            f"Record '{identifier}' length ({length:,} bp) exceeds the cloud resource limit of {max_length:,} bp."
        )
        return None, errors

    min_required = max(MIN_SEQUENCE_LENGTH, min_amplicon_size)
    if length < min_required:
        errors.append(
            f"Record '{identifier}' is too short ({length} bp). "
            f"Minimum required length is {min_required} bp to accommodate the configured amplicon size ({min_amplicon_size} bp)."
        )
        return None, errors

    num_a = sequence.count("A")
    num_t = sequence.count("T")
    num_g = sequence.count("G")
    num_c = sequence.count("C")
    ambiguous_positions = [(idx, ch) for idx, ch in enumerate(sequence, start=1) if ch in AMBIGUOUS_IUPAC_BASES]
    num_ambiguous = len(ambiguous_positions)

    # Documented convention: GC% and AT% use total sequence length as denominator.
    gc_percent = ((num_g + num_c) / length) * 100.0
    at_percent = ((num_a + num_t) / length) * 100.0

    if num_ambiguous > 0:
        warnings.append(
            f"Sequence contains {num_ambiguous} ambiguous IUPAC base(s) ({(num_ambiguous / length) * 100:.2f}%). "
            "GC% and AT% are computed over total sequence length. Primer candidates containing ambiguous bases will be rejected by APER."
        )

    parsed = ParsedSequence(
        identifier=identifier,
        description=description,
        sequence=sequence,
        length=length,
        num_a=num_a,
        num_t=num_t,
        num_g=num_g,
        num_c=num_c,
        num_ambiguous=num_ambiguous,
        gc_percent=gc_percent,
        at_percent=at_percent,
        ambiguous_positions=ambiguous_positions,
        warnings=warnings,
    )
    return parsed, errors


def validate_design_parameters(params: DesignParameters, sequence_length: Optional[int] = None) -> List[str]:
    """Validate parameter bounds, relationships, and compatibility with the input template length."""
    errors: List[str] = []

    if params.min_primer_len < 10 or params.max_primer_len > 36:
        errors.append("Primer length bounds must lie between 10 bp and 36 bp.")
    if not (params.min_primer_len <= params.opt_primer_len <= params.max_primer_len):
        errors.append(
            f"Primer lengths must satisfy Min ({params.min_primer_len}) <= Opt ({params.opt_primer_len}) <= Max ({params.max_primer_len})."
        )

    if params.min_tm < 30.0 or params.max_tm > 90.0:
        errors.append("Melting temperature bounds must lie between 30.0°C and 90.0°C.")
    if not (params.min_tm <= params.opt_tm <= params.max_tm):
        errors.append(
            f"Melting temperatures must satisfy Min ({params.min_tm}°C) <= Opt ({params.opt_tm}°C) <= Max ({params.max_tm}°C)."
        )

    if params.min_gc < 10.0 or params.max_gc > 90.0:
        errors.append("GC content bounds must lie between 10.0% and 90.0%.")
    if not (params.min_gc <= params.opt_gc <= params.max_gc):
        errors.append(
            f"GC content must satisfy Min ({params.min_gc}%) <= Opt ({params.opt_gc}%) <= Max ({params.max_gc}%)."
        )

    if params.min_amplicon_size < 40:
        errors.append("Minimum amplicon size must be at least 40 bp.")
    if not (params.min_amplicon_size <= params.opt_amplicon_size <= params.max_amplicon_size):
        errors.append(
            f"Amplicon size must satisfy Min ({params.min_amplicon_size} bp) <= Preferred ({params.opt_amplicon_size} bp) <= Max ({params.max_amplicon_size} bp)."
        )
    if params.max_amplicon_size < 2 * params.min_primer_len:
        errors.append(
            f"Maximum amplicon size ({params.max_amplicon_size} bp) cannot be smaller than twice the minimum primer length ({2 * params.min_primer_len} bp)."
        )

    if sequence_length is not None and params.min_amplicon_size > sequence_length:
        errors.append(
            f"Incompatible amplicon size: minimum amplicon size ({params.min_amplicon_size} bp) exceeds template sequence length ({sequence_length} bp)."
        )

    if params.max_tm_diff < 0.0 or params.max_tm_diff > 20.0:
        errors.append("Maximum Tm difference must be between 0.0°C and 20.0°C.")
    if params.max_homopolymer < 1 or params.max_homopolymer > 15:
        errors.append("Maximum homopolymer length must be between 1 and 15.")
    if params.num_candidates < 1 or params.num_candidates > MAX_REQUESTED_CANDIDATES:
        errors.append(f"Candidate pairs requested must be between 1 and {MAX_REQUESTED_CANDIDATES}.")
    if params.top_n < 1 or params.top_n > 20:
        errors.append("Final recommended pairs must be between 1 and 20.")

    if params.mv_conc <= 0.0 or params.dv_conc < 0.0 or params.dntp_conc < 0.0 or params.dna_conc <= 0.0:
        errors.append("Salt, dNTP, and primer concentrations must be valid positive numbers (divalent/dNTP >= 0).")
    if params.gc_clamp not in (0, 1, 2):
        errors.append("GC clamp must be 0, 1, or 2.")

    # Optional regions validation (1-based start, length)
    if (params.target_start is None) != (params.target_length is None):
        errors.append("Target region requires both start position and length (or leave both blank).")
    elif params.target_start is not None and params.target_length is not None:
        if params.target_start < 1 or params.target_length < 1:
            errors.append("Target region start and length must be >= 1.")
        elif sequence_length is not None and (params.target_start - 1 + params.target_length) > sequence_length:
            errors.append("Target region extends beyond the end of the template sequence.")

    if (params.excluded_start is None) != (params.excluded_length is None):
        errors.append("Excluded region requires both start position and length (or leave both blank).")
    elif params.excluded_start is not None and params.excluded_length is not None:
        if params.excluded_start < 1 or params.excluded_length < 1:
            errors.append("Excluded region start and length must be >= 1.")
        elif sequence_length is not None and (params.excluded_start - 1 + params.excluded_length) > sequence_length:
            errors.append("Excluded region extends beyond the end of the template sequence.")

    return errors
