"""Thermodynamic calculations using primer3-py (Nearest Neighbor Tm, hairpin, homodimer, heterodimer)."""

from dataclasses import dataclass
from typing import Optional

import primer3

from modules.config import DesignParameters
from modules.sequence_analysis import compute_wallace_tm, has_ambiguous_bases


@dataclass
class ThermoStructureResult:
    """Thermodynamic secondary structure summary with documented units.

    Primer3-py returns dg and dh in cal/mol and ds in cal/(mol*K).
    We store both raw library units and converted kcal/mol values for display.
    """

    structure_found: bool
    tm_c: float
    dg_cal_mol: float
    dh_cal_mol: float
    ds_cal_mol_k: float
    dg_kcal_mol: float
    dh_kcal_mol: float
    ascii_structure: Optional[str] = None
    unavailable_reason: Optional[str] = None


def calculate_nearest_neighbor_tm(
    seq: str,
    mv_conc: float = 50.0,
    dv_conc: float = 1.5,
    dntp_conc: float = 0.6,
    dna_conc: float = 50.0,
) -> Optional[float]:
    """Calculate melting temperature (°C) using Primer3 Nearest-Neighbor thermodynamics."""
    if not seq or has_ambiguous_bases(seq):
        return None
    return float(
        primer3.calc_tm(
            seq.upper(),
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc,
        )
    )


def calculate_wallace_approximation(seq: str) -> float:
    """Educational Wallace Rule approximation Tm = 2(A+T) + 4(G+C)."""
    return compute_wallace_tm(seq)


def _convert_thermo_result(raw_res) -> ThermoStructureResult:
    """Convert primer3 ThermoResult (cal/mol) into structured dataclass (with kcal/mol)."""
    found = bool(getattr(raw_res, "structure_found", False))
    tm_val = float(getattr(raw_res, "tm", 0.0))
    dg_cal = float(getattr(raw_res, "dg", 0.0))
    dh_cal = float(getattr(raw_res, "dh", 0.0))
    ds_cal = float(getattr(raw_res, "ds", 0.0))
    ascii_struct = getattr(raw_res, "ascii_structure", None)
    if ascii_struct is not None and not str(ascii_struct).strip():
        ascii_struct = None
    return ThermoStructureResult(
        structure_found=found,
        tm_c=round(tm_val, 3),
        dg_cal_mol=round(dg_cal, 2),
        dh_cal_mol=round(dh_cal, 2),
        ds_cal_mol_k=round(ds_cal, 2),
        dg_kcal_mol=round(dg_cal / 1000.0, 3),
        dh_kcal_mol=round(dh_cal / 1000.0, 3),
        ascii_structure=ascii_struct if found else None,
        unavailable_reason=None,
    )


def analyze_hairpin(seq: str, params: DesignParameters) -> ThermoStructureResult:
    """Evaluate intramolecular hairpin formation using primer3.calc_hairpin."""
    if not seq or has_ambiguous_bases(seq):
        return ThermoStructureResult(
            structure_found=False,
            tm_c=0.0,
            dg_cal_mol=0.0,
            dh_cal_mol=0.0,
            ds_cal_mol_k=0.0,
            dg_kcal_mol=0.0,
            dh_kcal_mol=0.0,
            unavailable_reason="Ambiguous or empty sequence cannot be folded with Primer3.",
        )
    raw = primer3.calc_hairpin(
        seq.upper(),
        mv_conc=params.mv_conc,
        dv_conc=params.dv_conc,
        dntp_conc=params.dntp_conc,
        dna_conc=params.dna_conc,
        output_structure=True,
    )
    return _convert_thermo_result(raw)


def analyze_homodimer(seq: str, params: DesignParameters) -> ThermoStructureResult:
    """Evaluate self-dimer (homodimer) formation using primer3.calc_homodimer."""
    if not seq or has_ambiguous_bases(seq):
        return ThermoStructureResult(
            structure_found=False,
            tm_c=0.0,
            dg_cal_mol=0.0,
            dh_cal_mol=0.0,
            ds_cal_mol_k=0.0,
            dg_kcal_mol=0.0,
            dh_kcal_mol=0.0,
            unavailable_reason="Ambiguous or empty sequence cannot be evaluated for homodimer.",
        )
    raw = primer3.calc_homodimer(
        seq.upper(),
        mv_conc=params.mv_conc,
        dv_conc=params.dv_conc,
        dntp_conc=params.dntp_conc,
        dna_conc=params.dna_conc,
        output_structure=True,
    )
    return _convert_thermo_result(raw)


def analyze_heterodimer(seq1: str, seq2: str, params: DesignParameters) -> ThermoStructureResult:
    """Evaluate cross-dimer (heterodimer) formation using primer3.calc_heterodimer."""
    if not seq1 or not seq2 or has_ambiguous_bases(seq1) or has_ambiguous_bases(seq2):
        return ThermoStructureResult(
            structure_found=False,
            tm_c=0.0,
            dg_cal_mol=0.0,
            dh_cal_mol=0.0,
            ds_cal_mol_k=0.0,
            dg_kcal_mol=0.0,
            dh_kcal_mol=0.0,
            unavailable_reason="Ambiguous or empty sequence cannot be evaluated for heterodimer.",
        )
    raw = primer3.calc_heterodimer(
        seq1.upper(),
        seq2.upper(),
        mv_conc=params.mv_conc,
        dv_conc=params.dv_conc,
        dntp_conc=params.dntp_conc,
        dna_conc=params.dna_conc,
        output_structure=True,
    )
    return _convert_thermo_result(raw)
