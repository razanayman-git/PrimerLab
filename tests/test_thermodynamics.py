"""Tests for Primer3-py thermodynamic calculations and unit conversions."""

import pytest

from modules.config import DesignParameters
from modules.thermodynamics import (
    analyze_hairpin,
    analyze_heterodimer,
    analyze_homodimer,
    calculate_nearest_neighbor_tm,
)


def test_nearest_neighbor_tm_and_ambiguous():
    params = DesignParameters()
    tm = calculate_nearest_neighbor_tm(
        "GTACGTAGCTAGCATCGATC",
        mv_conc=params.mv_conc,
        dv_conc=params.dv_conc,
        dntp_conc=params.dntp_conc,
        dna_conc=params.dna_conc,
    )
    assert tm is not None
    assert 40.0 < tm < 80.0
    assert calculate_nearest_neighbor_tm("GTACGTAGCNAGCATCGATC") is None


def test_hairpin_and_dimer_unit_conversion():
    params = DesignParameters()
    # Palindromic sequence forms strong hairpin and homodimer
    pal = "CGCGAATTCGCGCGAATTCG"
    hp = analyze_hairpin(pal, params)
    hd = analyze_homodimer(pal, params)
    het = analyze_heterodimer("CGCGAATTCGCGCGAATTCG", "CGAATTCGCGCGAATTCGCG", params)

    assert hp.structure_found is True
    assert hp.dg_kcal_mol == pytest.approx(round(hp.dg_cal_mol / 1000.0, 3))
    assert hp.dh_kcal_mol == pytest.approx(round(hp.dh_cal_mol / 1000.0, 3))
    assert hd.structure_found is True
    assert het.structure_found is True
    assert het.unavailable_reason is None


def test_ambiguous_primer_thermo_marked_unavailable():
    params = DesignParameters()
    res = analyze_hairpin("ATGCGTNACGTAGCTAGCTA", params)
    assert res.unavailable_reason is not None
