# PrimerLab Scientific Methodology & Computational Algorithm

## 1. Research Question
*“How can computational primer design and automated multi-criteria evaluation improve the selection of suitable primer pairs for dye-based quantitative PCR?”*

## 2. Assay Scope (Dye-Based qPCR Only)
PrimerLab is restricted to **SYBR Green / intercalating-dye qPCR**, configuring Primer3 with:
- `PRIMER_TASK = "generic"`
- `PRIMER_PICK_LEFT_PRIMER = 1`
- `PRIMER_PICK_RIGHT_PRIMER = 1`
- `PRIMER_PICK_INTERNAL_OLIGO = 0` (probe design disabled)

---

## 3. Biophysical & Sequence Calculations

1. **GC and AT Content:**
   $$\mathrm{GC\%} = \frac{N_G + N_C}{L_{\text{total}}} \times 100, \qquad \mathrm{AT\%} = \frac{N_A + N_T}{L_{\text{total}}} \times 100$$
   For sequences containing IUPAC ambiguous symbols, the total sequence length $L_{\text{total}}$ is used as the documented denominator. Ambiguous bases inside candidate primers trigger mandatory APER rejection.

2. **Melting Temperature ($T_m$):**
   - **Primary Calculation:** Nearest-Neighbor thermodynamic method via `primer3.calc_tm` parameterized with monovalent salt (`mv_conc`), divalent $\mathrm{Mg}^{2+}$ (`dv_conc`), `dntp_conc`, and `dna_conc`.
   - **Educational Approximation:** Wallace Rule $T_m = 2(A + T) + 4(G + C)$ (displayed strictly for teaching).
   - **Pair Difference:** $\Delta T_m = |T_{m,\text{fwd}} - T_{m,\text{rev}}|$.

3. **Thermodynamic Secondary Structures:**
   Hairpin (`calc_hairpin`), homodimer (`calc_homodimer`), and heterodimer (`calc_heterodimer`) structures return $T_m$ (°C), $\Delta G$ (cal/mol), $\Delta H$ (cal/mol), and $\Delta S$ (cal/(mol·K)). PrimerLab converts $\Delta G$ and $\Delta H$ to **kcal/mol** by dividing by $1{,}000$.

4. **Amplicon Coordinates:**
   Using Primer3's 0-based coordinate convention (`left_pos` = 0-based start of forward primer; `right_pos` = 0-based rightmost 3' coordinate of reverse primer binding block on the sense strand):
   $$\text{Amplicon Length} = \text{right\_pos} - \text{left\_pos} + 1$$
   User-facing coordinates are displayed as 1-based inclusive indices alongside 0-based internal indices.

---

## 4. APER Multi-Criteria Quality Scoring Formulation

For **accepted** candidates only, APER computes a normalized computational suitability score between $0$ and $100$:

$$\text{Quality Score} = 100 \times \sum_{i=1}^{7} w_i \, s_i$$

where $\sum_{i=1}^{7} w_i = 1$ and each suitability component $s_i \in [0, 1]$ is defined as:

- **Target-Bounded Suitability** ($T_m$, GC%, Amplicon Size) given lower bound $L$, optimal target $O$, and upper bound $U$:
  $$s(x; L, O, U) = \begin{cases} 1, & x = O \\ \mathrm{clip}\!\left(\frac{x - L}{O - L}, 0, 1\right), & L \le x < O \\ \mathrm{clip}\!\left(\frac{U - x}{U - O}, 0, 1\right), & O < x \le U \\ 0, & \text{otherwise} \end{cases}$$
  For paired metrics ($T_m$ and GC%), $s_{\text{pair}} = \frac{1}{2}(s_{\text{fwd}} + s_{\text{rev}})$.

- **$T_m$ Compatibility:** $s_{\Delta T_m} = \mathrm{clip}\!\left(1 - \frac{\Delta T_m}{\Delta T_{m,\max}}, 0, 1\right)$.

- **Thermodynamic Secondary Structure Quality** (Hairpin, Homodimer, Heterodimer):
  - Missing/unavailable calculation $\rightarrow$ `None` (never substituted with zero; marks custom score unavailable if weight $> 0$).
  - No predicted structure (`structure_found == False`) $\rightarrow$ $s = 1.0$.
  - Predicted structure with melting temperature $T_{m,\text{struct}}$ and threshold $T_{\max}$:
    $$s = \mathrm{clip}\!\left(1 - \frac{\max(0, T_{m,\text{struct}})}{T_{\max}}, 0, 1\right)$$

**Default Illustrative Weights** (configurable academic preferences, not universal experimental predictors):
$T_m$ Suitability (20%), $\Delta T_m$ Compatibility (15%), GC% Suitability (15%), Amplicon Size (10%), Hairpin Quality (15%), Homodimer Quality (10%), Heterodimer Quality (15%).

---

## 5. Full Computational Pipeline Pseudocode

```text
BEGIN
  Receive DNA sequence and design parameters.
  Validate the DNA sequence (whitespace cleanup, uppercase, IUPAC check, length bounds).
  Validate design parameters (bounds, relationships, compatibility with template length).
  Calculate exploratory sequence statistics (A/T/G/C/ambiguous counts, GC%, AT%).
  Request candidate primer pairs using Primer3 (PRIMER_PICK_INTERNAL_OLIGO = 0).

  IF no candidate pairs are returned:
      Display Primer3 diagnostic information (LEFT/RIGHT/PAIR_EXPLAIN).
      Suggest reviewing design constraints.
      STOP.
  END IF

  Remove duplicate candidates.

  FOR each unique candidate pair:
      Calculate or retrieve scientific properties (NN Tm, GC%, coordinates, thermodynamics, local matches).
      Evaluate all mandatory hard design constraints.
      Record all failed constraints.
      Record advisory warnings separately.

      IF all mandatory constraints are satisfied:
          Classify candidate as Accepted.
          Calculate optional APER weighted quality score (if required components available).
      ELSE:
          Classify candidate as Rejected.
          Store rejection reasons.
      END IF
  END FOR

  IF no accepted candidates exist:
      Display evaluation summary and rejection breakdown.
      STOP.
  END IF

  Rank accepted candidates using selected mode (Native Primer3 penalty OR APER score with deterministic tie-breaking).
  Select up to five highest-ranked accepted candidates.
  Select Rank 1 candidate as the recommended pair.
  Generate deterministic scientific explanation and Rank 2 comparison using actual calculated values.
  Generate interactive Plotly visualizations and downloadable CSV/FASTA/TXT/PDF reports.
END
```
