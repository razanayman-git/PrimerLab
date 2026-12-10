"""Educational explanations for the PrimerLab Scientific Guide page."""

from typing import List, Tuple

SCIENTIFIC_GUIDE_TOPICS: List[Tuple[str, str]] = [
    (
        "1. What is PCR?",
        "Polymerase Chain Reaction (PCR) is an enzymatic method for exponentially amplifying a specific DNA segment "
        "in vitro through repeated thermal cycles of denaturation, primer annealing, and DNA polymerase extension."
    ),
    (
        "2. What is Quantitative PCR (qPCR)?",
        "Quantitative PCR (real-time PCR) monitors DNA amplification after each thermal cycle using fluorescence, "
        "allowing quantification of the initial target template via the quantification cycle (Cq / Ct) rather than only end-point detection."
    ),
    (
        "3. What is a Primer?",
        "A primer is a short, chemically synthesized single-stranded DNA oligonucleotide (typically 18–25 nucleotides) "
        "whose 3'-OH end provides the initiation point for DNA polymerase synthesis."
    ),
    (
        "4. What is a Forward Primer?",
        "The forward primer is written 5'→3' and matches the sense (coding) strand of the DNA template, annealing to "
        "the complementary antisense strand to initiate synthesis toward the reverse primer region."
    ),
    (
        "5. What is a Reverse Primer?",
        "The reverse primer is written 5'→3' and is the reverse complement of the downstream end of the sense strand, "
        "annealing to the sense strand so polymerase extends back toward the forward primer site."
    ),
    (
        "6. What is an Amplicon?",
        "An amplicon is the double-stranded DNA product bounded by the 5' end of the forward primer and the 5' end "
        "of the reverse primer (on the opposite strand). For SYBR Green qPCR, optimal amplicons are typically 70–200 bp "
        "to ensure rapid, efficient amplification."
    ),
    (
        "7. What is SYBR Green?",
        "SYBR Green I is an asymmetrical cyanine dye that emits strong fluorescence when intercalated into the minor groove "
        "of double-stranded DNA. Because it binds any double-stranded DNA (including primer-dimers or off-target products), "
        "primer specificity and minimal dimer formation are critical."
    ),
    (
        "8. What is Melting Temperature (Tm)?",
        "Melting temperature (Tm) is the temperature at which 50% of primer-template duplexes are hybridized and 50% are dissociated. "
        "For educational estimation, the Wallace Rule gives an approximation:\n\n"
        r"$$T_m \approx 2(A + T) + 4(G + C)$$" + "\n\n"
        "However, PrimerLab uses the far more accurate Nearest-Neighbor thermodynamic method for actual primer design."
    ),
    (
        "9. What is GC Content?",
        "GC content is the percentage of guanine (G) and cytosine (C) bases in a DNA sequence:\n\n"
        r"$$\mathrm{GC\%} = \frac{G + C}{L_{\text{total}}} \times 100$$" + "\n\n"
        "G≡C base pairs form three hydrogen bonds (versus two for A=T) and stronger base-stacking interactions, raising duplex stability."
    ),
    (
        "10. What is a Hairpin?",
        "A hairpin is an intramolecular secondary structure formed when a single primer folds back on itself via internal "
        "complementary nucleotides, competing with template annealing."
    ),
    (
        "11. What is a Primer Dimer?",
        "A primer dimer forms when primer molecules hybridize to each other instead of the template. If a 3' end hybridizes "
        "and is extended by polymerase, it generates short double-stranded artifacts that consume reagents and distort SYBR Green fluorescence."
    ),
    (
        "12. What is a Homodimer?",
        "A homodimer (self-dimer) occurs when two identical copies of the same primer (Forward–Forward or Reverse–Reverse) hybridize."
    ),
    (
        "13. What is a Heterodimer?",
        "A heterodimer (cross-dimer) occurs when the forward primer hybridizes with the reverse primer."
    ),
    (
        "14. What is Primer Specificity?",
        "Primer specificity is the ability of a primer pair to amplify exclusively the intended target locus without binding "
        "off-target templates. PrimerLab performs local exact-match screening within the submitted sequence and links directly to "
        "NCBI Primer-BLAST for genome-wide verification."
    ),
    (
        "15. What is the Nearest-Neighbor Model?",
        "The Nearest-Neighbor (NN) model (SantaLucia, 1998) calculates duplex enthalpy (ΔH) and entropy (ΔS) by summing "
        "experimentally measured thermodynamic parameters of adjacent dinucleotide steps, adjusted for monovalent/divalent salt, dNTP, and oligo concentrations:\n\n"
        r"$$\Delta G^\circ = \Delta H^\circ - T\Delta S^\circ$$"
    ),
    (
        "16. What is the Primer3 Algorithm?",
        "Primer3 is the standard open-source primer design engine that scans candidate windows along a template sequence, "
        "evaluates length, Tm, GC%, homopolymers, and thermodynamic secondary structures, and pairs compatible forward and reverse primers."
    ),
    (
        "17. What is the Primer3 Penalty?",
        "Primer3 assigns a penalty score summarizing deviations from optimal primer length, Tm, GC%, ΔTm, and product size. "
        "A lower Primer3 penalty indicates closer adherence to Primer3's configured target objectives."
    ),
    (
        "18. What is Automatic Primer Evaluation?",
        "Automatic Primer Evaluation (part of APER) independently audits every unique candidate returned by Primer3, "
        "re-deriving sequence, coordinate, local specificity, and thermodynamic properties, then checking mandatory hard constraints "
        "and recording all failure reasons and advisory warnings."
    ),
    (
        "19. What is Multi-Criteria Decision-Making (MCDM)?",
        "Multi-Criteria Decision-Making evaluates alternatives across multiple competing criteria (e.g., Tm optimality, ΔTm balance, "
        "GC content, amplicon size, hairpin/dimer avoidance) using explicit, inspectable mathematical rules."
    ),
    (
        "20. What is Weighted Quality Scoring?",
        "APER calculates a bounded suitability score s_i ∈ [0, 1] for each criterion i and combines them with normalized user weights w_i (Σw_i = 1):\n\n"
        r"$$\mathrm{Quality\ Score} = 100 \times \sum_{i} w_i \, s_i$$" + "\n\n"
        "This score reflects adherence to configurable computational preferences, not experimental amplification probability."
    ),
    (
        "21. What is Explainable Computational Ranking?",
        "Explainable ranking ensures every score and selection decision is fully traceable to raw biophysical values, "
        "normalized sub-scores, weight contributions, and deterministic Rank 1 vs Rank 2 comparisons—with no black-box ML claims."
    ),
    (
        "22. Probe-Based vs Dye-Based qPCR",
        "Probe-based qPCR (e.g., TaqMan) uses a third internal fluorescent hydrolysis probe for sequence-specific signal, "
        "whereas dye-based qPCR (e.g., SYBR Green) uses an intercalating dsDNA dye requiring only forward and reverse primers."
    ),
    (
        "23. Why Does PrimerLab Not Design Probes?",
        "PrimerLab is purposefully engineered for dye-based qPCR (SYBR Green), where probe design is unnecessary and explicitly disabled "
        "(PRIMER_PICK_INTERNAL_OLIGO = 0). Instead, computational rigor is concentrated on Automatic Primer Evaluation and Ranking (APER)."
    ),
    (
        "24. Why is Experimental Validation Necessary?",
        "In silico thermodynamic models cannot capture all biological factors (chromatin accessibility, polymerase kinetics, "
        "non-target transcripts across the genome, or primer synthesis purity). Wet-lab melt-curve analysis, standard-curve "
        "efficiency testing, and product verification remain essential."
    ),
]
