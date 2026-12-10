# PrimerLab Software Testing & Quality Assurance Report

## Test Environment
- **Python Version:** 3.12.16 (isolated `.venv` managed via `uv`)
- **Test Runner:** `pytest 8.4.2`
- **Key Libraries Verified:** `primer3-py 2.4.0`, `biopython 1.88`, `streamlit 1.68.0`, `plotly 6.9.0`, `pandas 2.3.3`, `numpy 2.5.5`, `reportlab 4.5.1`
- **Execution Command:** `.\.venv\Scripts\python.exe -m pytest -v`
- **Result:** **37 passed in 9.96s** (0 failed, 0 skipped)

---

## Automated Test Suite Coverage

| Test Module | Cases | Scope Verified | Status |
|---|---:|---|---|
| `tests/test_validation.py` | 8 | Raw/FASTA parsing, multi-record FASTA, lowercase & multiline cleanup, empty input, invalid characters & RNA `U` rejection, IUPAC ambiguous base detection without silent mutation, too-short sequence, >50,000 bp limit, parameter bounds | PASSED |
| `tests/test_sequence_analysis.py` | 5 | GC%, AT%, reverse complement, Wallace approximation, homopolymer runs, sliding-window GC & bounds error | PASSED |
| `tests/test_thermodynamics.py` | 3 | Nearest-Neighbor Tm, hairpin/homodimer/heterodimer structures, `cal/mol` to `kcal/mol` unit conversions, ambiguous sequence unavailable marking | PASSED |
| `tests/test_primer_design.py` | 3 | Explicit probe disable (`PRIMER_PICK_INTERNAL_OLIGO = 0`), real Primer3 candidate generation & coordinate/amplicon verification, 0-candidate diagnostic suggestions | PASSED |
| `tests/test_primer_evaluation.py` | 1 | Property extraction, 0-based vs 1-based coordinates, template strand matching | PASSED |
| `tests/test_primer_filtering.py` | 4 | Hard-constraint acceptance, multi-reason rejection (length, Tm, ΔTm, GC%, amplicon, homopolymer, hairpin, heterodimer), advisory warning separation, `None` acceptance rate when 0 evaluated | PASSED |
| `tests/test_quality_scoring.py` | 5 | Piecewise-linear suitability & boundary cases, `[0, 100]` bounds, weight normalization & zero-weight handling, missing-data policy (never replaced with 0), rejected candidate exclusion | PASSED |
| `tests/test_primer_ranking.py` | 3 | Descending APER vs ascending Primer3 ranking, deterministic tie-breaking, Top 5 selection, weight recalculation, empty accepted pool | PASSED |
| `tests/test_recommendation.py` | 1 | Actual property grounding, Rank 2 comparison accuracy, no fabricated experimental-validation claims | PASSED |
| `tests/test_specificity.py` | 2 | Unique template match, reverse-complement binding, alternative template amplicon detection | PASSED |
| `tests/test_report_generator.py` | 1 | In-memory CSV (all & top), FASTA, TXT, and ReportLab PDF (`%PDF-`) generation | PASSED |
| `tests/test_app_ui.py` | 1 | Full Streamlit `AppTest` flow: startup, "Try Example Sequence" execution, all 10 navigation pages, ranking mode switch & recalculation (`CAND-001` → `CAND-073`), reset weights, clear input | PASSED |

---

## Live Example Sequence Verification (`examples/sample.fasta`)
- **Template:** `PrimerLab_Synthetic_Demo_01` (720 bp, 50.42% GC)
- **Primer3 Requested / Returned / Unique Evaluated:** 100 / 100 / 100
- **APER Accepted / Rejected:** 100 (100.0%) / 0 (0.0%)
- **Rank 1 (Mode A — Native Primer3 Penalty):** `CAND-001` (Penalty = `0.0643`, Amplicon = `172 bp`, APER = `69.64`)
- **Rank 1 (Mode B — APER Weighted Score):** `CAND-073` (top APER suitability across all 100 accepted candidates)
- **Example PDF Report Generated:** `examples/example_scientific_report.pdf`

---

## Unverified / Pending External Steps
- **Public Streamlit Community Cloud Deployment:** Requires the project owner's authenticated GitHub repository push and Streamlit Community Cloud (`share.streamlit.io`) login, after which an unauthenticated browser verification should be performed on the live `*.streamlit.app` URL.
