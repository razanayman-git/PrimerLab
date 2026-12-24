# PrimerLab — Advanced qPCR Primer Design, Automatic Evaluation, and Intelligent Ranking Platform

**Tagline:** *Design. Evaluate. Rank. Discover the Best Primer Pair.*

## Academic Affiliation
- **Institution:** University of Baghdad
- **College:** College of Artificial Intelligence
- **Department:** Department of Bioinformatics Application
- **Academic Level:** Master's degree
- **Student Name(s):** Razan Ayman, Ola Mahmoud

---

## Overview

**PrimerLab** is a full-stack bioinformatics web application built for designing, evaluating, filtering, and ranking forward and reverse primers for **dye-based quantitative PCR (qPCR)** (e.g., **SYBR Green**).

### Mandatory Scope: No Probe Design
PrimerLab **does not** design TaqMan probes, hydrolysis probes, internal oligonucleotides, or molecular beacons (`PRIMER_PICK_INTERNAL_OLIGO = 0`). Instead, its primary scientific and computational contribution is **APER (Automatic Primer Evaluation and Ranking)**.

### Core Capabilities (APER Pipeline)
1. **DNA Input & Validation:** Supports manual DNA/FASTA paste and `.fasta`/`.fa`/`.fna`/`.txt` uploads parsed with Biopython (`Bio.SeqIO`), including multi-record selection and IUPAC validation.
2. **Primer3-py Computation Engine:** Generates up to 100 candidate primer pairs using Nearest-Neighbor thermodynamics (`SantaLucia 1998`).
3. **Scientific Property Extraction:** Computes length, Nearest-Neighbor T<sub>m</sub>, educational Wallace T<sub>m</sub>, GC%, ΔT<sub>m</sub>, homopolymers, amplicon coordinates, hairpin/homodimer/heterodimer structures, and local template matches.
4. **Hard-Constraint Filtering:** Rejects unsuitable candidates, records every violated constraint, and separates advisory warnings from mandatory failures.
5. **Dual-Mode Transparent Ranking:**
   * **Mode A (Default):** Native Primer3 pair penalty (ascending).
   * **Mode B:** Configurable APER Weighted Quality Score (0–100).
6. **Explainable Recommendations:** Dynamically explains why Rank 1 was selected and compares Rank 1 against Rank 2 using actual calculated properties.
7. **Interactive Visualizations & Exports:** Plotly charts, sequence binding maps, and downloadable **CSV**, **FASTA**, **TXT**, and **ReportLab PDF** scientific reports.

---

## Local Installation & Usage

### Prerequisites
- Python 3.11 or 3.12

### Setup
```bash
git clone <your-repository-url>
cd PrimerLab
python -m venv .venv
# Windows:
.venv\Scripts\activate
# Linux / macOS:
source .venv/bin/activate

pip install -r requirements.txt
```

### Run the Web Application
```bash
streamlit run app.py
```

### Run Automated Tests
```bash
pytest -v
```

---

## Project Structure
```text
PrimerLab/
├── app.py
├── modules/
│   ├── config.py
│   ├── guide_content.py
│   ├── primer_design.py
│   ├── primer_evaluation.py
│   ├── primer_filtering.py
│   ├── primer_ranking.py
│   ├── quality_scoring.py
│   ├── recommendation_engine.py
│   ├── report_generator.py
│   ├── sequence_analysis.py
│   ├── specificity.py
│   ├── thermodynamics.py
│   ├── validation.py
│   └── visualization.py
├── assets/
│   ├── logo.svg
│   └── styles.css
├── examples/
│   └── sample.fasta
├── tests/
├── .streamlit/config.toml
├── requirements.txt
├── README.md
├── DEPLOYMENT.md
├── SCIENTIFIC_METHODOLOGY.md
└── TESTING_REPORT.md
```

---

## Scientific Disclaimer
This application is intended for academic and research purposes. Computational primer design and quality ranking do not guarantee experimental amplification efficiency or specificity. All primer pairs require wet-lab experimental validation (e.g., melt-curve analysis, standard-curve efficiency, and gel/sequencing verification), as well as genome-wide specificity screening via NCBI Primer-BLAST.
