"""Downloadable scientific reports (CSV, FASTA, TXT, and ReportLab PDF) using in-memory buffers."""

from datetime import datetime, timezone
import io
from typing import Dict, List, Optional

import pandas as pd
from reportlab.graphics.charts.barcharts import HorizontalBarChart
from reportlab.graphics.shapes import Drawing, String
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from modules.config import (
    ACADEMIC_LEVEL,
    APP_NAME,
    APP_SUBTITLE,
    COLLEGE,
    CRITERION_LABELS,
    DEFAULT_ACADEMIC_YEAR,
    DEFAULT_STUDENT_NAMES,
    DEFAULT_SUPERVISOR_NAME,
    DEPARTMENT,
    INSTITUTION,
    VERIFIED_REFERENCES,
    APERWeights,
    DesignParameters,
)
from modules.primer_evaluation import EvaluatedCandidate
from modules.primer_filtering import FilteringSummary
from modules.primer_ranking import RankingMode
from modules.recommendation_engine import RecommendationExplanation
from modules.validation import ParsedSequence


def candidates_to_dataframe(candidates: List[EvaluatedCandidate]) -> pd.DataFrame:
    """Convert evaluated candidates into a flat Pandas DataFrame."""
    rows = []
    for c in candidates:
        rows.append(
            {
                "Rank": c.rank if c.rank is not None else "",
                "Candidate_ID": c.candidate_id,
                "Status": c.status,
                "Forward_Primer_5_3": c.forward_seq,
                "Reverse_Primer_5_3": c.reverse_seq,
                "Forward_Len_bp": c.forward_len,
                "Reverse_Len_bp": c.reverse_len,
                "Forward_Tm_C": c.forward_tm,
                "Reverse_Tm_C": c.reverse_tm,
                "Delta_Tm_C": c.delta_tm,
                "Forward_GC_Pct": c.forward_gc,
                "Reverse_GC_Pct": c.reverse_gc,
                "Amplicon_Len_bp": c.amplicon_len,
                "Forward_Pos_1based": f"{c.forward_start_1}-{c.forward_end_1}",
                "Reverse_Pos_1based": f"{c.reverse_start_1}-{c.reverse_end_1}",
                "Max_Homopolymer": c.max_homopolymer,
                "Fwd_Hairpin_Tm_C": c.forward_hairpin.tm_c if c.forward_hairpin.structure_found else 0.0,
                "Rev_Hairpin_Tm_C": c.reverse_hairpin.tm_c if c.reverse_hairpin.structure_found else 0.0,
                "Fwd_Homodimer_Tm_C": c.forward_homodimer.tm_c if c.forward_homodimer.structure_found else 0.0,
                "Rev_Homodimer_Tm_C": c.reverse_homodimer.tm_c if c.reverse_homodimer.structure_found else 0.0,
                "Heterodimer_Tm_C": c.heterodimer.tm_c if c.heterodimer.structure_found else 0.0,
                "Heterodimer_dG_kcal_mol": c.heterodimer.dg_kcal_mol if c.heterodimer.structure_found else 0.0,
                "Local_Fwd_Matches": c.specificity.forward_match_count,
                "Local_Rev_Matches": c.specificity.reverse_match_count,
                "Primer3_Pair_Penalty": c.primer3_pair_penalty,
                "APER_Quality_Score": c.aper_score if c.aper_score is not None else "",
                "Rejection_Reasons": "; ".join(c.rejection_reasons) if c.rejection_reasons else "None",
                "Advisory_Warnings": "; ".join(c.advisory_warnings) if c.advisory_warnings else "None",
            }
        )
    return pd.DataFrame(rows)


def generate_csv_bytes(candidates: List[EvaluatedCandidate]) -> bytes:
    """Return UTF-8 CSV bytes for a list of evaluated or top candidates."""
    df = candidates_to_dataframe(candidates)
    return df.to_csv(index=False).encode("utf-8")


def generate_primers_fasta(top_candidates: List[EvaluatedCandidate], sequence_id: str) -> bytes:
    """Return FASTA bytes containing forward and reverse primer sequences for top pairs."""
    lines: List[str] = []
    for c in top_candidates:
        rank_label = f"Rank{c.rank}" if c.rank is not None else "Unranked"
        lines.append(
            f">{sequence_id}_{rank_label}_{c.candidate_id}_Forward "
            f"direction=5to3 pos={c.forward_start_1}-{c.forward_end_1} "
            f"len={c.forward_len}bp Tm={c.forward_tm}C GC={c.forward_gc}% amplicon={c.amplicon_len}bp"
        )
        lines.append(c.forward_seq)
        lines.append(
            f">{sequence_id}_{rank_label}_{c.candidate_id}_Reverse "
            f"direction=5to3 pos={c.reverse_start_1}-{c.reverse_end_1} "
            f"len={c.reverse_len}bp Tm={c.reverse_tm}C GC={c.reverse_gc}% amplicon={c.amplicon_len}bp"
        )
        lines.append(c.reverse_seq)
    return ("\n".join(lines) + "\n").encode("utf-8")


def generate_txt_report(
    parsed_seq: ParsedSequence,
    params: DesignParameters,
    weights: APERWeights,
    summary: FilteringSummary,
    top_candidates: List[EvaluatedCandidate],
    explanation: Optional[RecommendationExplanation],
    ranking_mode: RankingMode,
    academic_meta: Optional[Dict[str, str]] = None,
) -> bytes:
    """Generate a comprehensive plain-text scientific report."""
    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    meta = academic_meta or {}
    norm_w = weights.normalized()

    lines: List[str] = [
        "=" * 80,
        f"{APP_NAME} — {APP_SUBTITLE}",
        f"Institution: {INSTITUTION} | {COLLEGE} | {DEPARTMENT} ({ACADEMIC_LEVEL})",
        f"Students: {meta.get('students', DEFAULT_STUDENT_NAMES)} | Supervisor: {meta.get('supervisor', DEFAULT_SUPERVISOR_NAME)} | Year: {meta.get('year', DEFAULT_ACADEMIC_YEAR)}",
        f"Analysis Date: {now_str}",
        "Probe Design Status: DISABLED (SYBR Green / dye-based qPCR forward & reverse primers only)",
        "=" * 80,
        "",
        "1. INPUT SEQUENCE SUMMARY",
        f"   Sequence ID        : {parsed_seq.identifier}",
        f"   Length             : {parsed_seq.length:,} bp",
        f"   Nucleotide Counts  : A={parsed_seq.num_a}, T={parsed_seq.num_t}, G={parsed_seq.num_g}, C={parsed_seq.num_c}, Ambiguous={parsed_seq.num_ambiguous}",
        f"   GC / AT Content    : GC={parsed_seq.gc_percent:.2f}% | AT={parsed_seq.at_percent:.2f}%",
        "",
        "2. DESIGN PARAMETERS",
        f"   Primer Length      : {params.min_primer_len} - {params.opt_primer_len} - {params.max_primer_len} bp",
        f"   Melting Temp (Tm)  : {params.min_tm} - {params.opt_tm} - {params.max_tm} °C (Max ΔTm = {params.max_tm_diff} °C)",
        f"   GC Content         : {params.min_gc} - {params.opt_gc} (rank target) - {params.max_gc} %",
        f"   Amplicon Size      : {params.min_amplicon_size} - {params.opt_amplicon_size} (rank target) - {params.max_amplicon_size} bp",
        f"   Max Homopolymer    : {params.max_homopolymer} bp | GC Clamp: {params.gc_clamp}",
        f"   Salts / Conc       : Na+={params.mv_conc} mM, Mg2+={params.dv_conc} mM, dNTP={params.dntp_conc} mM, Primer={params.dna_conc} nM",
        f"   Thermo Thresholds  : Hairpin ≤ {params.max_hairpin_tm}°C, Homodimer ≤ {params.max_homodimer_tm}°C, Heterodimer ≤ {params.max_heterodimer_tm}°C",
        "",
        "3. AUTOMATIC PRIMER EVALUATION (APER) SUMMARY",
        f"   Requested          : {summary.requested_count}",
        f"   Returned (Primer3) : {summary.returned_count}",
        f"   Duplicates Removed : {summary.duplicates_removed}",
        f"   Unique Evaluated   : {summary.evaluated_count}",
        f"   Accepted           : {summary.accepted_count}" + (f" ({summary.acceptance_rate:.2f}%)" if summary.acceptance_rate is not None else " (N/A)"),
        f"   Rejected           : {summary.rejected_count}" + (f" ({summary.rejection_rate:.2f}%)" if summary.rejection_rate is not None else " (N/A)"),
        "",
        "4. RANKING METHOD & WEIGHTS",
        f"   Active Ranking Mode: {'Native Primer3 Penalty' if ranking_mode == 'primer3' else 'APER Weighted Quality Score'}",
        "   APER Formula       : Quality Score = 100 * sum(w_i * s_i)",
    ]
    for k, w in norm_w.items():
        lines.append(f"     - {CRITERION_LABELS.get(k, k)}: {w * 100:.1f}%")

    lines.append("")
    lines.append("5. TOP RECOMMENDED PRIMER PAIRS")
    if not top_candidates:
        lines.append("   No accepted primer pairs met all mandatory constraints.")
    else:
        for c in top_candidates:
            aper_str = f"{c.aper_score:.2f}/100" if c.aper_score is not None else "N/A"
            lines.extend(
                [
                    f"   Rank {c.rank} ({c.candidate_id}) | Penalty={c.primer3_pair_penalty:.4f} | APER={aper_str} | Amplicon={c.amplicon_len} bp",
                    f"     Forward (5'->3'): {c.forward_seq} (len={c.forward_len}, Tm={c.forward_tm}°C, GC={c.forward_gc}%, pos={c.forward_start_1}-{c.forward_end_1})",
                    f"     Reverse (5'->3'): {c.reverse_seq} (len={c.reverse_len}, Tm={c.reverse_tm}°C, GC={c.reverse_gc}%, pos={c.reverse_start_1}-{c.reverse_end_1})",
                    f"     ΔTm={c.delta_tm}°C | Hairpin(F/R)={c.forward_hairpin.tm_c}/{c.reverse_hairpin.tm_c}°C | Homodimer(F/R)={c.forward_homodimer.tm_c}/{c.reverse_homodimer.tm_c}°C | Heterodimer={c.heterodimer.tm_c}°C (ΔG={c.heterodimer.dg_kcal_mol} kcal/mol)",
                ]
            )

    lines.append("")
    lines.append("6. SCIENTIFIC EXPLANATION (RANK 1)")
    if explanation:
        lines.append(f"   {explanation.summary_paragraph}")
        if explanation.comparison_with_rank2:
            lines.append(f"   Comparison with Rank 2: {explanation.comparison_with_rank2}")
    else:
        lines.append("   No Rank 1 candidate available.")

    lines.extend(
        [
            "",
            "7. SCIENTIFIC LIMITATIONS & DISCLAIMER",
            "   - Local specificity checks evaluate exact matches within the submitted template only.",
            "   - Genome-wide specificity must be verified externally (e.g., NCBI Primer-BLAST).",
            "   - Computational suitability scores do not guarantee wet-lab PCR efficiency or specificity.",
            "   - All selected primers require experimental validation (melt-curve, gel electrophoresis, efficiency curve).",
            "=" * 80,
        ]
    )
    return "\n".join(lines).encode("utf-8")


def _build_contribution_drawing(explanation: RecommendationExplanation) -> Drawing:
    """Create a native ReportLab horizontal bar chart of APER weighted contributions."""
    drawing = Drawing(460, 175)
    rows = explanation.breakdown_rows
    labels = [r.criterion_label.replace(" Suitability", "").replace(" Thermodynamic Quality", "") for r in rows][::-1]
    values = [float(r.weighted_contribution or 0.0) for r in rows][::-1]

    chart = HorizontalBarChart()
    chart.x = 165
    chart.y = 20
    chart.height = 130
    chart.width = 270
    chart.data = [values]
    chart.categoryAxis.categoryNames = labels
    chart.categoryAxis.labels.fontSize = 7.5
    chart.valueAxis.valueMin = 0
    chart.valueAxis.valueMax = max(25.0, max(values) + 5.0) if values else 25.0
    chart.valueAxis.labels.fontSize = 7.5
    chart.bars[0].fillColor = colors.HexColor("#0D9488")
    chart.bars[0].strokeColor = colors.HexColor("#0F172A")

    title = String(165, 160, f"APER Score Contributions (pts) — {explanation.recommended_candidate.candidate_id}", fontSize=9.5, fillColor=colors.HexColor("#0F172A"))
    drawing.add(title)
    drawing.add(chart)
    return drawing


def generate_pdf_report(
    parsed_seq: ParsedSequence,
    params: DesignParameters,
    weights: APERWeights,
    summary: FilteringSummary,
    top_candidates: List[EvaluatedCandidate],
    explanation: Optional[RecommendationExplanation],
    ranking_mode: RankingMode,
    academic_meta: Optional[Dict[str, str]] = None,
) -> bytes:
    """Generate a publication-grade scientific PDF report in an in-memory BytesIO buffer."""
    buffer = io.BytesIO()
    doc = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=1.6 * cm,
        leftMargin=1.6 * cm,
        topMargin=1.6 * cm,
        bottomMargin=1.6 * cm,
        title=f"{APP_NAME} Scientific Report",
    )

    styles = getSampleStyleSheet()
    navy = colors.HexColor("#0F172A")
    teal = colors.HexColor("#0D9488")
    light_bg = colors.HexColor("#F1F5F9")

    h1 = ParagraphStyle("PL_H1", parent=styles["Heading1"], textColor=navy, fontSize=17, spaceAfter=6)
    h2 = ParagraphStyle("PL_H2", parent=styles["Heading2"], textColor=teal, fontSize=12.5, spaceBefore=10, spaceAfter=4)
    body = ParagraphStyle("PL_Body", parent=styles["BodyText"], fontSize=9.3, leading=13, spaceAfter=4)
    mono = ParagraphStyle("PL_Mono", parent=styles["Code"], fontSize=8.0, leading=10.5)

    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    meta = academic_meta or {}
    norm_w = weights.normalized()

    story = []
    story.append(Paragraph(f"<b>{APP_NAME}</b> — {APP_SUBTITLE}", h1))
    story.append(
        Paragraph(
            f"<b>Academic Affiliation:</b> {INSTITUTION} | {COLLEGE} | {DEPARTMENT} ({ACADEMIC_LEVEL})<br/>"
            f"<b>Student(s):</b> {meta.get('students', DEFAULT_STUDENT_NAMES)} | "
            f"<b>Supervisor:</b> {meta.get('supervisor', DEFAULT_SUPERVISOR_NAME)} | "
            f"<b>Academic Year:</b> {meta.get('year', DEFAULT_ACADEMIC_YEAR)}<br/>"
            f"<b>Date of Analysis:</b> {now_str} | <b>Assay Mode:</b> Dye-Based qPCR (SYBR Green) — Probe Design Disabled",
            body,
        )
    )
    story.append(Spacer(1, 6))

    # 1. Input Sequence
    story.append(Paragraph("1. Input DNA Sequence Summary", h2))
    seq_table_data = [
        ["Sequence ID", parsed_seq.identifier, "Total Length", f"{parsed_seq.length:,} bp"],
        ["Base Counts (A / T / G / C)", f"{parsed_seq.num_a} / {parsed_seq.num_t} / {parsed_seq.num_g} / {parsed_seq.num_c}", "Ambiguous Bases", f"{parsed_seq.num_ambiguous}"],
        ["GC Content", f"{parsed_seq.gc_percent:.2f}%", "AT Content", f"{parsed_seq.at_percent:.2f}%"],
    ]
    seq_tbl = Table(seq_table_data, colWidths=[4.2 * cm, 5.4 * cm, 3.6 * cm, 4.4 * cm])
    seq_tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (0, -1), light_bg),
                ("BACKGROUND", (2, 0), (2, -1), light_bg),
                ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
                ("FONTSIZE", (0, 0), (-1, -1), 8.5),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("PADDING", (0, 0), (-1, -1), 4),
            ]
        )
    )
    story.append(seq_tbl)

    # 2. Design Parameters & Methodology
    story.append(Paragraph("2. Design Parameters & Scientific Methodology", h2))
    story.append(
        Paragraph(
            "Primers were generated using Primer3-py (PRIMER_TASK='generic', PRIMER_PICK_LEFT_PRIMER=1, "
            "PRIMER_PICK_RIGHT_PRIMER=1, PRIMER_PICK_INTERNAL_OLIGO=0) using Nearest-Neighbor thermodynamic parameters "
            "(SantaLucia 1998). Returned candidates were audited by the Automatic Primer Evaluation and Ranking (APER) pipeline.",
            body,
        )
    )
    param_data = [
        ["Primer Length", f"{params.min_primer_len}–{params.opt_primer_len}–{params.max_primer_len} bp", "Melting Temp (Tm)", f"{params.min_tm}–{params.opt_tm}–{params.max_tm} °C"],
        ["GC Content", f"{params.min_gc}–{params.opt_gc}–{params.max_gc}%", "Max ΔTm / Poly-X", f"{params.max_tm_diff}°C / {params.max_homopolymer} bp"],
        ["Amplicon Size", f"{params.min_amplicon_size}–{params.opt_amplicon_size}–{params.max_amplicon_size} bp", "Thermo Cutoffs (HP/HD/Het)", f"{params.max_hairpin_tm}°C / {params.max_homodimer_tm}°C / {params.max_heterodimer_tm}°C"],
        ["Reaction Salts", f"Na+ {params.mv_conc} mM, Mg2+ {params.dv_conc} mM", "dNTP / Primer Conc", f"{params.dntp_conc} mM / {params.dna_conc} nM"],
    ]
    p_tbl = Table(param_data, colWidths=[3.8 * cm, 5.2 * cm, 4.2 * cm, 4.4 * cm])
    p_tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (0, -1), light_bg),
                ("BACKGROUND", (2, 0), (2, -1), light_bg),
                ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
                ("FONTSIZE", (0, 0), (-1, -1), 8.2),
                ("PADDING", (0, 0), (-1, -1), 4),
            ]
        )
    )
    story.append(p_tbl)

    # 3. APER Summary
    story.append(Paragraph("3. Automatic Primer Evaluation (APER) Filtering Summary", h2))
    acc_txt = f"{summary.acceptance_rate:.2f}%" if summary.acceptance_rate is not None else "N/A"
    rej_txt = f"{summary.rejection_rate:.2f}%" if summary.rejection_rate is not None else "N/A"
    story.append(
        Paragraph(
            f"<b>Requested:</b> {summary.requested_count} | <b>Returned by Primer3:</b> {summary.returned_count} | "
            f"<b>Duplicates Removed:</b> {summary.duplicates_removed} | <b>Unique Evaluated:</b> {summary.evaluated_count} | "
            f"<b>Accepted:</b> {summary.accepted_count} ({acc_txt}) | <b>Rejected:</b> {summary.rejected_count} ({rej_txt})",
            body,
        )
    )

    # 4. Ranking Formula & Weights
    story.append(Paragraph("4. Ranking Method, Formula & Configurable Weights", h2))
    mode_name = "Native Primer3 Penalty (ascending)" if ranking_mode == "primer3" else "APER Weighted Quality Score (descending)"
    story.append(
        Paragraph(
            f"<b>Active Ranking Mode:</b> {mode_name}. "
            "<b>Custom APER Formula:</b> Quality Score = 100 × Σ(w<sub>i</sub> × s<sub>i</sub>), where w<sub>i</sub> are normalized academic preference weights "
            "(Σw<sub>i</sub> = 1) and s<sub>i</sub> ∈ [0, 1] are bounded criterion suitability scores.",
            body,
        )
    )
    w_rows = [["Evaluation Criterion", "Assigned Weight (%)"]]
    for k, w in norm_w.items():
        w_rows.append([CRITERION_LABELS.get(k, k), f"{w * 100:.1f}%"])
    w_tbl = Table(w_rows, colWidths=[12.0 * cm, 5.6 * cm])
    w_tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), navy),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
                ("FONTSIZE", (0, 0), (-1, -1), 8.2),
                ("PADDING", (0, 0), (-1, -1), 3.5),
            ]
        )
    )
    story.append(w_tbl)

    # 5. Top 5 Recommended Primer Pairs
    story.append(Paragraph("5. Top Recommended Primer Pairs", h2))
    if not top_candidates:
        story.append(Paragraph("No accepted primer pairs met all configured hard constraints.", body))
    else:
        top_rows = [["Rank", "ID", "Forward / Reverse (5'→3')", "Tm (F/R)", "GC% (F/R)", "Amp", "Penalty", "APER"]]
        for c in top_candidates:
            seq_cell = Paragraph(f"F: {c.forward_seq}<br/>R: {c.reverse_seq}", mono)
            top_rows.append(
                [
                    str(c.rank),
                    c.candidate_id,
                    seq_cell,
                    f"{c.forward_tm:.1f}/{c.reverse_tm:.1f}",
                    f"{c.forward_gc:.0f}/{c.reverse_gc:.0f}",
                    f"{c.amplicon_len}",
                    f"{c.primer3_pair_penalty:.3f}",
                    f"{c.aper_score:.1f}" if c.aper_score is not None else "N/A",
                ]
            )
        t_tbl = Table(top_rows, colWidths=[1.0 * cm, 1.9 * cm, 6.7 * cm, 2.0 * cm, 1.8 * cm, 1.2 * cm, 1.5 * cm, 1.5 * cm])
        t_tbl.setStyle(
            TableStyle(
                [
                    ("BACKGROUND", (0, 0), (-1, 0), teal),
                    ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                    ("BACKGROUND", (0, 1), (-1, 1), colors.HexColor("#ECFDF5")),
                    ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
                    ("FONTSIZE", (0, 0), (-1, -1), 7.8),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("PADDING", (0, 0), (-1, -1), 3.5),
                ]
            )
        )
        story.append(t_tbl)

    # 6. Recommended Pair & Scientific Explanation + Chart
    if explanation:
        story.append(PageBreak())
        best = explanation.recommended_candidate
        story.append(Paragraph(f"6. Recommended Primer Pair (Rank 1: {best.candidate_id}) & Scientific Explanation", h2))
        story.append(Paragraph(explanation.summary_paragraph, body))
        if explanation.comparison_with_rank2:
            story.append(Paragraph(f"<b>Comparison with Rank 2:</b> {explanation.comparison_with_rank2}", body))

        story.append(Spacer(1, 4))
        story.append(_build_contribution_drawing(explanation))
        story.append(Spacer(1, 6))

        story.append(Paragraph("7. Thermodynamic Analysis of Recommended Pair", h2))
        thermo_rows = [
            ["Structure Check", "Found?", "Structure Tm (°C)", "ΔG (kcal/mol)", "ΔH (kcal/mol)", "ΔS (cal/mol·K)"],
            [
                "Forward Hairpin",
                "Yes" if best.forward_hairpin.structure_found else "No",
                f"{best.forward_hairpin.tm_c:.2f}",
                f"{best.forward_hairpin.dg_kcal_mol:.3f}",
                f"{best.forward_hairpin.dh_kcal_mol:.3f}",
                f"{best.forward_hairpin.ds_cal_mol_k:.2f}",
            ],
            [
                "Reverse Hairpin",
                "Yes" if best.reverse_hairpin.structure_found else "No",
                f"{best.reverse_hairpin.tm_c:.2f}",
                f"{best.reverse_hairpin.dg_kcal_mol:.3f}",
                f"{best.reverse_hairpin.dh_kcal_mol:.3f}",
                f"{best.reverse_hairpin.ds_cal_mol_k:.2f}",
            ],
            [
                "Forward Homodimer",
                "Yes" if best.forward_homodimer.structure_found else "No",
                f"{best.forward_homodimer.tm_c:.2f}",
                f"{best.forward_homodimer.dg_kcal_mol:.3f}",
                f"{best.forward_homodimer.dh_kcal_mol:.3f}",
                f"{best.forward_homodimer.ds_cal_mol_k:.2f}",
            ],
            [
                "Reverse Homodimer",
                "Yes" if best.reverse_homodimer.structure_found else "No",
                f"{best.reverse_homodimer.tm_c:.2f}",
                f"{best.reverse_homodimer.dg_kcal_mol:.3f}",
                f"{best.reverse_homodimer.dh_kcal_mol:.3f}",
                f"{best.reverse_homodimer.ds_cal_mol_k:.2f}",
            ],
            [
                "Pair Heterodimer",
                "Yes" if best.heterodimer.structure_found else "No",
                f"{best.heterodimer.tm_c:.2f}",
                f"{best.heterodimer.dg_kcal_mol:.3f}",
                f"{best.heterodimer.dh_kcal_mol:.3f}",
                f"{best.heterodimer.ds_cal_mol_k:.2f}",
            ],
        ]
        th_tbl = Table(thermo_rows, colWidths=[3.8 * cm, 1.8 * cm, 2.8 * cm, 3.0 * cm, 3.0 * cm, 3.2 * cm])
        th_tbl.setStyle(
            TableStyle(
                [
                    ("BACKGROUND", (0, 0), (-1, 0), navy),
                    ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                    ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
                    ("FONTSIZE", (0, 0), (-1, -1), 8.0),
                    ("PADDING", (0, 0), (-1, -1), 4),
                ]
            )
        )
        story.append(th_tbl)

    # 8. Specificity Limitations, Experimental Validation, References
    story.append(Paragraph("8. Specificity Limitations & Experimental Validation Requirements", h2))
    story.append(
        Paragraph(
            "<b>Specificity Scope:</b> Local specificity checks evaluate exact primer matches within the submitted DNA template only. "
            "Genome-wide specificity against non-target transcripts or genomic DNA must be verified externally using NCBI Primer-BLAST "
            "(https://www.ncbi.nlm.nih.gov/tools/primer-blast/).<br/>"
            "<b>Experimental Disclaimer:</b> Computational primer design and APER suitability scores do not guarantee experimental "
            "amplification efficiency or specificity. Wet-lab validation (standard curve efficiency, melt-curve single-peak verification, "
            "and agarose gel / sequencing confirmation) is mandatory.",
            body,
        )
    )

    story.append(Paragraph("9. Scientific References", h2))
    for idx, ref in enumerate(VERIFIED_REFERENCES, start=1):
        story.append(
            Paragraph(
                f"[{idx}] {ref['authors']}. <i>{ref['title']}</i>. {ref['venue']}. {ref['url']}",
                body,
            )
        )

    doc.build(story)
    return buffer.getvalue()
