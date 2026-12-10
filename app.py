"""PrimerLab — Advanced qPCR Primer Design, Automatic Evaluation, and Intelligent Ranking Platform."""

from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import streamlit as st

from modules.config import (
    ACADEMIC_LEVEL,
    APP_NAME,
    APP_SUBTITLE,
    APP_TAGLINE,
    COLLEGE,
    CRITERION_LABELS,
    DEFAULT_ACADEMIC_YEAR,
    DEFAULT_EXAMPLE_DESCRIPTION,
    DEFAULT_EXAMPLE_ID,
    DEFAULT_EXAMPLE_SEQUENCE,
    DEFAULT_STUDENT_NAMES,
    DEFAULT_SUPERVISOR_NAME,
    DEPARTMENT,
    ENGLISH_ARABIC_GLOSSARY,
    INSTITUTION,
    MAX_REQUESTED_CANDIDATES,
    VERIFIED_REFERENCES,
    APERWeights,
    DesignParameters,
)
from modules.guide_content import SCIENTIFIC_GUIDE_TOPICS
from modules.primer_design import PrimerDesignResult, run_primer3_design
from modules.primer_evaluation import EvaluatedCandidate, evaluate_all_candidates
from modules.primer_filtering import FilteringSummary, apply_hard_constraints
from modules.primer_ranking import RankingMode, rank_accepted_candidates
from modules.quality_scoring import score_all_candidates
from modules.recommendation_engine import (
    RecommendationExplanation,
    generate_recommendation_explanation,
)
from modules.report_generator import (
    candidates_to_dataframe,
    generate_csv_bytes,
    generate_primers_fasta,
    generate_pdf_report,
    generate_txt_report,
)
from modules.sequence_analysis import (
    compute_reverse_complement,
    compute_sliding_window_gc,
    nucleotide_composition_summary,
)
from modules.validation import (
    ParsedSequence,
    parse_fasta_or_raw,
    validate_design_parameters,
    validate_sequence_record,
)
from modules.visualization import (
    build_alignment_html,
    plot_acceptance_rejection_pie,
    plot_amplicon_lengths,
    plot_filtering_funnel,
    plot_gc_comparison,
    plot_gc_vs_at,
    plot_multicriteria_radar,
    plot_nucleotide_bar,
    plot_nucleotide_pie,
    plot_penalties_and_aper,
    plot_primer_binding_map,
    plot_quality_contribution_bar,
    plot_quality_heatmap,
    plot_rejection_reasons_bar,
    plot_sliding_window_gc,
    plot_thermo_structures_comparison,
    plot_tm_comparison,
    plot_top_ranking_bar,
)

ASSETS_DIR = Path(__file__).parent / "assets"
EXAMPLES_DIR = Path(__file__).parent / "examples"

PAGES = [
    "Home",
    "Primer Designer",
    "Sequence Analysis",
    "Automatic Primer Evaluation",
    "Primer Ranking and Recommendation",
    "Thermodynamic Analysis",
    "Specificity Check",
    "Results and Reports",
    "Scientific Guide",
    "About the Project",
]

st.set_page_config(
    page_title="PrimerLab — qPCR Primer Design & APER",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)


def _load_css() -> None:
    css_path = ASSETS_DIR / "styles.css"
    if css_path.exists():
        st.markdown(f"<style>{css_path.read_text(encoding='utf-8')}</style>", unsafe_allow_html=True)


def _load_logo_svg() -> str:
    svg_path = ASSETS_DIR / "logo.svg"
    if svg_path.exists():
        return svg_path.read_text(encoding="utf-8")
    return ""


def _load_example_fasta_text() -> str:
    fasta_path = EXAMPLES_DIR / "sample.fasta"
    if fasta_path.exists():
        return fasta_path.read_text(encoding="utf-8")
    return f">{DEFAULT_EXAMPLE_ID} {DEFAULT_EXAMPLE_DESCRIPTION}\n{DEFAULT_EXAMPLE_SEQUENCE}\n"


def _init_session_state() -> None:
    defaults = {
        "nav_page": "Home",
        "raw_sequence_text": "",
        "parsed_records": [],
        "selected_record_idx": 0,
        "active_sequence": None,
        "sequence_errors": [],
        "params": DesignParameters(),
        "weights": APERWeights(),
        "ranking_mode": "primer3",
        "design_result": None,
        "evaluated_candidates": [],
        "filtering_summary": None,
        "ranked_candidates": [],
        "top_candidates": [],
        "recommendation": None,
        "selected_candidate_id": None,
        "pipeline_executed": False,
        "student_names": DEFAULT_STUDENT_NAMES,
        "supervisor_name": DEFAULT_SUPERVISOR_NAME,
        "academic_year": DEFAULT_ACADEMIC_YEAR,
    }
    for k, v in defaults.items():
        if k not in st.session_state:
            st.session_state[k] = v


def _go_to_page(page: str) -> None:
    st.session_state["nav_page"] = page


def _reset_param_widget_keys(p: DesignParameters) -> None:
    mapping = {
        "p_min_len": p.min_primer_len,
        "p_opt_len": p.opt_primer_len,
        "p_max_len": p.max_primer_len,
        "p_min_tm": p.min_tm,
        "p_opt_tm": p.opt_tm,
        "p_max_tm": p.max_tm,
        "p_min_gc": p.min_gc,
        "p_opt_gc": p.opt_gc,
        "p_max_gc": p.max_gc,
        "p_min_amp": p.min_amplicon_size,
        "p_opt_amp": p.opt_amplicon_size,
        "p_max_amp": p.max_amplicon_size,
        "p_max_tm_diff": p.max_tm_diff,
        "p_max_poly": p.max_homopolymer,
        "p_num_cand": p.num_candidates,
        "p_top_n": p.top_n,
        "p_mv_conc": p.mv_conc,
        "p_dv_conc": p.dv_conc,
        "p_dntp_conc": p.dntp_conc,
        "p_dna_conc": p.dna_conc,
        "p_max_hp_tm": p.max_hairpin_tm,
        "p_max_hd_tm": p.max_homodimer_tm,
        "p_max_het_tm": p.max_heterodimer_tm,
        "p_gc_clamp": p.gc_clamp,
        "p_target_start": 0 if p.target_start is None else p.target_start,
        "p_target_len": 0 if p.target_length is None else p.target_length,
        "p_excl_start": 0 if p.excluded_start is None else p.excluded_start,
        "p_excl_len": 0 if p.excluded_length is None else p.excluded_length,
    }
    for key, val in mapping.items():
        st.session_state[key] = val


def _reset_weight_widget_keys(w: APERWeights) -> None:
    st.session_state["w_tm_suit"] = int(round(w.tm_suitability * 100))
    st.session_state["w_tm_comp"] = int(round(w.tm_compatibility * 100))
    st.session_state["w_gc_suit"] = int(round(w.gc_suitability * 100))
    st.session_state["w_amp_suit"] = int(round(w.amplicon_suitability * 100))
    st.session_state["w_hp_qual"] = int(round(w.hairpin_quality * 100))
    st.session_state["w_hd_qual"] = int(round(w.homodimer_quality * 100))
    st.session_state["w_het_qual"] = int(round(w.heterodimer_quality * 100))


def _cb_reset_default_params() -> None:
    p = DesignParameters()
    st.session_state["params"] = p
    _reset_param_widget_keys(p)


def _cb_reset_default_weights() -> None:
    w = APERWeights()
    st.session_state["weights"] = w
    _reset_weight_widget_keys(w)
    if st.session_state.get("pipeline_executed") and st.session_state.get("evaluated_candidates"):
        _recalculate_scoring_and_ranking()


def _cb_clear_input() -> None:
    st.session_state["raw_sequence_text"] = ""
    st.session_state["seq_text_area"] = ""
    st.session_state["parsed_records"] = []
    st.session_state["selected_record_idx"] = 0
    st.session_state["active_sequence"] = None
    st.session_state["sequence_errors"] = []
    st.session_state["design_result"] = None
    st.session_state["evaluated_candidates"] = []
    st.session_state["filtering_summary"] = None
    st.session_state["ranked_candidates"] = []
    st.session_state["top_candidates"] = []
    st.session_state["recommendation"] = None
    st.session_state["selected_candidate_id"] = None
    st.session_state["pipeline_executed"] = False


def _recalculate_scoring_and_ranking() -> None:
    """Recompute APER weighted scores, ranking, and recommendation without re-running Primer3."""
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])
    params: DesignParameters = st.session_state["params"]
    weights: APERWeights = st.session_state["weights"]
    mode: RankingMode = st.session_state["ranking_mode"]

    if not evaluated:
        st.session_state["ranked_candidates"] = []
        st.session_state["top_candidates"] = []
        st.session_state["recommendation"] = None
        return

    score_all_candidates(evaluated, params, weights)
    ranked, top_n = rank_accepted_candidates(evaluated, mode=mode, top_n=params.top_n)
    st.session_state["ranked_candidates"] = ranked
    st.session_state["top_candidates"] = top_n
    st.session_state["recommendation"] = generate_recommendation_explanation(
        ranked_candidates=ranked,
        params=params,
        weights=weights,
        ranking_mode=mode,
    )
    if top_n:
        st.session_state["selected_candidate_id"] = top_n[0].candidate_id
    elif evaluated:
        st.session_state["selected_candidate_id"] = evaluated[0].candidate_id


def _execute_full_pipeline(parsed_seq: ParsedSequence, params: DesignParameters) -> None:
    """Execute the full Primer3 + APER computational pipeline."""
    design_res = run_primer3_design(parsed_seq, params)
    evaluated = evaluate_all_candidates(design_res.candidates, parsed_seq.sequence, params)
    summary = apply_hard_constraints(
        candidates=evaluated,
        params=params,
        requested_count=design_res.requested_count,
        returned_count=design_res.returned_count,
        duplicates_removed=design_res.duplicates_removed,
    )
    st.session_state["design_result"] = design_res
    st.session_state["evaluated_candidates"] = evaluated
    st.session_state["filtering_summary"] = summary
    st.session_state["pipeline_executed"] = True
    _recalculate_scoring_and_ranking()


def _cb_load_example_and_go(run_immediately: bool = False) -> None:
    ex_text = _load_example_fasta_text()
    st.session_state["raw_sequence_text"] = ex_text
    st.session_state["seq_text_area"] = ex_text
    records, errs = parse_fasta_or_raw(ex_text)
    st.session_state["parsed_records"] = records
    st.session_state["selected_record_idx"] = 0
    st.session_state["sequence_errors"] = errs
    if records and not errs:
        rec_id, rec_desc, rec_seq = records[0]
        parsed_seq, val_errs = validate_sequence_record(
            rec_id, rec_desc, rec_seq, min_amplicon_size=st.session_state["params"].min_amplicon_size
        )
        st.session_state["active_sequence"] = parsed_seq
        st.session_state["sequence_errors"] = val_errs
        if run_immediately and parsed_seq is not None and not val_errs:
            _execute_full_pipeline(parsed_seq, st.session_state["params"])
    st.session_state["nav_page"] = "Primer Designer"


def _section_banner(title: str, subtitle: str) -> None:
    st.markdown(
        f"<div class='section-banner'><h2>{title}</h2><p>{subtitle}</p></div>",
        unsafe_allow_html=True,
    )


def _kpi_card(label: str, value: str, sub: str = "", variant: str = "") -> None:
    st.markdown(
        f"<div class='kpi-card {variant}'>"
        f"<div class='kpi-label'>{label}</div>"
        f"<div class='kpi-value'>{value}</div>"
        f"<div class='kpi-sub'>{sub}</div>"
        f"</div>",
        unsafe_allow_html=True,
    )


def _get_candidate_by_id(candidates: List[EvaluatedCandidate], cid: Optional[str]) -> Optional[EvaluatedCandidate]:
    if not candidates:
        return None
    for c in candidates:
        if c.candidate_id == cid:
            return c
    return candidates[0]


def _render_sidebar() -> None:
    with st.sidebar:
        logo_svg = _load_logo_svg()
        st.markdown(
            f"<div style='display:flex;align-items:center;gap:12px;margin-bottom:8px;'>"
            f"<div class='primerlab-logo-box' style='width:46px;height:46px;flex-shrink:0;'>{logo_svg}</div>"
            f"<div><div style='font-size:1.22rem;font-weight:800;color:#FFFFFF;line-height:1.15;'>{APP_NAME}</div>"
            f"<div style='font-size:0.75rem;color:#67E8F9;'>SYBR Green qPCR · No Probe</div></div>"
            f"</div>",
            unsafe_allow_html=True,
        )
        st.markdown("---")
        st.radio(
            "Navigation",
            options=PAGES,
            key="nav_page",
        )
        st.markdown("---")
        active_seq: Optional[ParsedSequence] = st.session_state.get("active_sequence")
        if active_seq:
            st.markdown(
                f"<div style='background:#1E293B;border:1px solid #16A34A;border-radius:10px;padding:10px 12px;"
                f"color:#F8FAFC;font-size:0.85rem;line-height:1.4;margin-bottom:8px;'>"
                f"<b style='color:#4ADE80;'>Active Template:</b><br>{active_seq.identifier} ({active_seq.length:,} bp)"
                f"</div>",
                unsafe_allow_html=True,
            )
        else:
            st.markdown(
                "<div style='background:#1E293B;border:1px solid #06B6D4;border-radius:10px;padding:10px 12px;"
                "color:#F8FAFC;font-size:0.85rem;line-height:1.4;margin-bottom:8px;'>"
                "No active DNA template loaded."
                "</div>",
                unsafe_allow_html=True,
            )

        summary: Optional[FilteringSummary] = st.session_state.get("filtering_summary")
        if summary:
            st.caption(
                f"APER: {summary.accepted_count} Accepted / {summary.rejected_count} Rejected "
                f"(of {summary.evaluated_count} unique)"
            )

        st.markdown("---")
        st.caption(f"{INSTITUTION}\n{COLLEGE}\n{DEPARTMENT}")


def _render_home_page() -> None:
    logo_svg = _load_logo_svg()
    st.markdown(
        f"""
        <div class="primerlab-hero">
            <div style="display:flex;align-items:center;gap:20px;flex-wrap:wrap;">
                <div class="primerlab-logo-box" style="width:82px;height:82px;flex-shrink:0;">{logo_svg}</div>
                <div>
                    <div class="tagline">{APP_TAGLINE}</div>
                    <h1>{APP_NAME}</h1>
                    <div class="subtitle">{APP_SUBTITLE}</div>
                </div>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    c1, c2, c3 = st.columns([1.2, 1.2, 2.0])
    with c1:
        st.button(
            "🚀 Start Primer Design",
            type="primary",
            width="stretch",
            on_click=_go_to_page,
            args=("Primer Designer",),
        )
    with c2:
        st.button(
            "🧬 Try Example Sequence",
            width="stretch",
            on_click=_cb_load_example_and_go,
            args=(True,),
        )
    with c3:
        st.info(
            "**Assay Scope Notice:** Designed strictly for **dye-based qPCR (e.g., SYBR Green)**. "
            "TaqMan, hydrolysis, and internal fluorescent **probe design is disabled** (`PRIMER_PICK_INTERNAL_OLIGO = 0`)."
        )

    st.markdown("### Scientific Introduction & Project Contribution")
    col_a, col_b = st.columns(2)
    with col_a:
        st.markdown(
            """
            **Quantitative PCR (qPCR) Primer Design**
            Dye-based quantitative PCR relies on intercalating fluorophores such as SYBR Green I, which bind any
            double-stranded DNA generated during amplification. Consequently, assay fidelity depends heavily on
            selecting forward and reverse primers with closely matched melting temperatures ($T_m$), balanced GC content,
            appropriate amplicon size (70–200 bp), and minimal hairpin or primer-dimer formation.

            **Research Question**
            *“How can computational primer design and automated multi-criteria evaluation improve the selection of
            suitable primer pairs for dye-based quantitative PCR?”*
            """
        )
    with col_b:
        st.markdown(
            """
            **Core Contribution: APER (Automatic Primer Evaluation and Ranking)**
            Rather than simply outputting raw Primer3 pairs, PrimerLab implements an independent, transparent
            **Automatic Primer Evaluation and Ranking (APER)** engine that:
            1. Generates up to 100 candidate primer pairs via **Primer3-py** (Nearest-Neighbor thermodynamics).
            2. Re-extracts sequence, coordinate, local binding, and secondary-structure properties.
            3. Enforces configurable **hard constraints**, recording every failure reason and advisory warning.
            4. Ranks accepted pairs via **Native Primer3 Penalty** or transparent **APER Multi-Criteria Scoring**.
            5. Explains deterministically why the **Rank 1** pair was recommended and exports publication-ready reports.
            """
        )

    st.markdown("### How It Works — End-to-End Computational Pipeline")
    steps = [
        "DNA Input",
        "Sequence Validation",
        "Primer3 Design",
        "Scientific Evaluation",
        "Candidate Filtering",
        "Quality Ranking",
        "Top 5 Primer Pairs",
        "Explainable Recommendation",
        "Scientific Report",
    ]
    steps_html = "".join(
        f"<div class='workflow-step'><div class='step-num'>{idx}</div>"
        f"<div class='step-title'>{title}</div></div>"
        for idx, title in enumerate(steps, start=1)
    )
    st.markdown(f"<div class='workflow-grid'>{steps_html}</div>", unsafe_allow_html=True)

    st.markdown("---")
    st.markdown("### Academic Affiliation & Project Metadata")
    aff_col1, aff_col2 = st.columns([1.2, 1.3])
    with aff_col1:
        st.markdown(
            f"""
            <div class="affiliation-box">
                <h4 style="margin-top:0;color:#0F172A;">🎓 {INSTITUTION}</h4>
                <p style="margin:4px 0;"><b>College:</b> {COLLEGE}</p>
                <p style="margin:4px 0;"><b>Department:</b> {DEPARTMENT}</p>
                <p style="margin:4px 0;"><b>Academic Level:</b> {ACADEMIC_LEVEL}</p>
                <p style="margin:4px 0;"><b>Students:</b> {st.session_state['student_names']}</p>
                <p style="margin:4px 0;"><b>Supervisor:</b> {st.session_state['supervisor_name']}</p>
                <p style="margin:4px 0;"><b>Academic Year:</b> {st.session_state['academic_year']}</p>
            </div>
            """,
            unsafe_allow_html=True,
        )
    with aff_col2:
        with st.expander("Edit Student, Supervisor, and Academic Year Placeholders (included in PDF/TXT reports)"):
            st.text_input("Student Name(s)", key="student_names")
            st.text_input("Professor / Supervisor Name", key="supervisor_name")
            st.text_input("Academic Year", key="academic_year")


def _render_sequence_summary_cards(parsed: ParsedSequence) -> None:
    short_id = parsed.identifier if len(parsed.identifier) <= 16 else parsed.identifier[:14] + "…"
    r1c1, r1c2, r1c3 = st.columns(3)
    with r1c1:
        _kpi_card("Sequence ID", short_id, f"Total Length: {parsed.length:,} bp", "navy")
    with r1c2:
        _kpi_card(
            "GC% / AT% Balance",
            f"{parsed.gc_percent:.1f}% / {parsed.at_percent:.1f}%",
            f"Ambiguous bases: {parsed.num_ambiguous}",
            "warning" if parsed.num_ambiguous > 0 else "success",
        )
    with r1c3:
        _kpi_card(
            "Purine / Pyrimidine",
            f"{parsed.num_a + parsed.num_g:,} / {parsed.num_t + parsed.num_c:,}",
            f"A: {parsed.num_a:,} · T: {parsed.num_t:,} · G: {parsed.num_g:,} · C: {parsed.num_c:,}",
            "cyan",
        )
    for w in parsed.warnings:
        st.warning(w)


def _render_results_dashboard(active_seq: ParsedSequence) -> None:
    design_res: Optional[PrimerDesignResult] = st.session_state.get("design_result")
    summary: Optional[FilteringSummary] = st.session_state.get("filtering_summary")
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])
    top_candidates: List[EvaluatedCandidate] = st.session_state.get("top_candidates", [])
    ranked_candidates: List[EvaluatedCandidate] = st.session_state.get("ranked_candidates", [])
    mode: RankingMode = st.session_state.get("ranking_mode", "primer3")

    if not design_res or not summary:
        return

    st.markdown("---")
    _section_banner(
        "Primer Results Dashboard",
        "Interactive summary of Primer3 candidate generation, APER hard-constraint evaluation, and top ranked primer pairs.",
    )

    if design_res.returned_count == 0:
        st.error(
            f"Primer3 returned 0 candidate primer pairs out of {design_res.requested_count} requested. "
            "No synthetic or fallback sequences were generated."
        )
        with st.expander("Primer3 Diagnostic Explanations", expanded=True):
            st.write("**Left Primer Explain:**", design_res.left_explain or "N/A")
            st.write("**Right Primer Explain:**", design_res.right_explain or "N/A")
            st.write("**Pair Explain:**", design_res.pair_explain or "N/A")
        if design_res.suggestions:
            st.info("**Suggested Parameters to Review:**\n" + "\n".join(f"- {s}" for s in design_res.suggestions))
        return

    best_pair = top_candidates[0] if top_candidates else None
    k1, k2, k3, k4 = st.columns(4)
    with k1:
        _kpi_card("Evaluated Pairs", f"{summary.evaluated_count}", f"Returned by Primer3: {summary.returned_count}", "navy")
    with k2:
        acc_pct = f"{summary.acceptance_rate:.1f}% acceptance" if summary.acceptance_rate is not None else "N/A"
        _kpi_card("Accepted Pairs", f"{summary.accepted_count}", acc_pct, "success")
    with k3:
        rej_pct = f"{summary.rejection_rate:.1f}% rejection" if summary.rejection_rate is not None else "N/A"
        _kpi_card("Rejected Pairs", f"{summary.rejected_count}", rej_pct, "error")
    with k4:
        _kpi_card("Top Recommended", f"{len(top_candidates)}", f"Target top {st.session_state['params'].top_n}", "cyan")

    st.markdown("<div style='height:8px;'></div>", unsafe_allow_html=True)
    k5, k6, k7 = st.columns(3)
    with k5:
        _kpi_card("Best Primer3 Penalty", f"{best_pair.primer3_pair_penalty:.4f}" if best_pair else "N/A", "Lower is closer to Primer3 targets")
    with k6:
        _kpi_card(
            "Best APER Score",
            f"{best_pair.aper_score:.1f} / 100" if (best_pair and best_pair.aper_score is not None) else "N/A",
            "Computational suitability score",
            "cyan",
        )
    with k7:
        _kpi_card("Best Amplicon Size", f"{best_pair.amplicon_len} bp" if best_pair else "N/A", "Predicted qPCR product", "success")

    if summary.accepted_count == 0:
        st.warning(
            f"Primer3 returned {summary.returned_count} pair(s) ({summary.evaluated_count} unique), "
            "but **0 pairs passed all APER mandatory hard constraints**. Inspect the rejection reasons below or in the APER page."
        )
        st.plotly_chart(plot_rejection_reasons_bar(summary), width="stretch")
        return

    if len(top_candidates) < st.session_state["params"].top_n:
        st.info(
            f"Note: Only **{len(top_candidates)}** accepted candidate pair(s) met all configured constraints "
            f"(fewer than the requested top {st.session_state['params'].top_n})."
        )

    # Ranking mode quick switcher
    mode_col1, mode_col2 = st.columns([1.4, 2.6])
    with mode_col1:
        selected_mode = st.radio(
            "Active Ranking Method",
            options=["primer3", "aper_weighted"],
            format_func=lambda x: "Native Primer3 Penalty (Default)" if x == "primer3" else "APER Weighted Quality Score",
            index=0 if mode == "primer3" else 1,
            horizontal=True,
            key="results_mode_radio",
        )
        if selected_mode != st.session_state["ranking_mode"]:
            st.session_state["ranking_mode"] = selected_mode
            _recalculate_scoring_and_ranking()
            st.rerun()
    with mode_col2:
        st.caption(
            "Note: The APER Quality Score is a transparent computational suitability metric (0–100) based on configurable academic weights—not a probability of experimental PCR success."
        )

    # Top Recommended Table
    st.markdown(f"### Top {len(top_candidates)} Recommended Primer Pairs")
    top_df = candidates_to_dataframe(top_candidates)[
        [
            "Rank",
            "Candidate_ID",
            "Forward_Primer_5_3",
            "Reverse_Primer_5_3",
            "Forward_Len_bp",
            "Reverse_Len_bp",
            "Forward_Tm_C",
            "Reverse_Tm_C",
            "Delta_Tm_C",
            "Forward_GC_Pct",
            "Reverse_GC_Pct",
            "Amplicon_Len_bp",
            "Forward_Pos_1based",
            "Reverse_Pos_1based",
            "Heterodimer_Tm_C",
            "Primer3_Pair_Penalty",
            "APER_Quality_Score",
            "Status",
        ]
    ]
    st.dataframe(top_df, width="stretch", hide_index=True)

    # Interactive Pair Selector & Binding Map
    st.markdown("### Interactive DNA Binding Map & Sequence Alignment")
    selectable_pool = ranked_candidates if ranked_candidates else evaluated
    cand_options = [c.candidate_id for c in selectable_pool]
    default_idx = cand_options.index(st.session_state["selected_candidate_id"]) if st.session_state.get("selected_candidate_id") in cand_options else 0
    selected_cid = st.selectbox(
        "Select Primer Pair to Inspect on Template",
        options=cand_options,
        index=default_idx,
        format_func=lambda cid: (
            f"Rank {_get_candidate_by_id(selectable_pool, cid).rank} — {cid} "
            f"(Amplicon {_get_candidate_by_id(selectable_pool, cid).amplicon_len} bp, "
            f"Penalty {_get_candidate_by_id(selectable_pool, cid).primer3_pair_penalty:.3f})"
        ),
    )
    st.session_state["selected_candidate_id"] = selected_cid
    sel_cand = _get_candidate_by_id(selectable_pool, selected_cid)

    if sel_cand:
        st.plotly_chart(plot_primer_binding_map(active_seq.length, sel_cand), width="stretch")
        st.markdown(build_alignment_html(active_seq.sequence, sel_cand), unsafe_allow_html=True)

        pcol1, pcol2, pcol3 = st.columns(3)
        with pcol1:
            st.markdown("**Forward Primer (5'→3')**")
            st.code(sel_cand.forward_seq, language=None)
            st.caption(f"1-based: {sel_cand.forward_start_1}–{sel_cand.forward_end_1} | 0-based: {sel_cand.forward_start_0}–{sel_cand.forward_end_0}")
        with pcol2:
            st.markdown("**Reverse Primer (5'→3')**")
            st.code(sel_cand.reverse_seq, language=None)
            st.caption(f"1-based: {sel_cand.reverse_start_1}–{sel_cand.reverse_end_1} | 0-based: {sel_cand.reverse_start_0}–{sel_cand.reverse_end_0}")
        with pcol3:
            st.markdown(f"**Predicted Amplicon ({sel_cand.amplicon_len} bp)**")
            st.code(sel_cand.amplicon_seq, language=None)

        with st.expander("Inspect Score Breakdown & Thermodynamic Details for Selected Pair"):
            b1, b2 = st.columns(2)
            with b1:
                st.write("**Normalized Criterion Scores (0–1):**")
                st.json({CRITERION_LABELS.get(k, k): v for k, v in sel_cand.criterion_scores.items()})
            with b2:
                st.write("**Thermodynamic Details (Tm °C / ΔG kcal/mol):**")
                st.json(
                    {
                        "Forward Hairpin": {"found": sel_cand.forward_hairpin.structure_found, "tm_c": sel_cand.forward_hairpin.tm_c, "dg_kcal_mol": sel_cand.forward_hairpin.dg_kcal_mol},
                        "Reverse Hairpin": {"found": sel_cand.reverse_hairpin.structure_found, "tm_c": sel_cand.reverse_hairpin.tm_c, "dg_kcal_mol": sel_cand.reverse_hairpin.dg_kcal_mol},
                        "Forward Homodimer": {"found": sel_cand.forward_homodimer.structure_found, "tm_c": sel_cand.forward_homodimer.tm_c, "dg_kcal_mol": sel_cand.forward_homodimer.dg_kcal_mol},
                        "Reverse Homodimer": {"found": sel_cand.reverse_homodimer.structure_found, "tm_c": sel_cand.reverse_homodimer.tm_c, "dg_kcal_mol": sel_cand.reverse_homodimer.dg_kcal_mol},
                        "Heterodimer": {"found": sel_cand.heterodimer.structure_found, "tm_c": sel_cand.heterodimer.tm_c, "dg_kcal_mol": sel_cand.heterodimer.dg_kcal_mol},
                    }
                )

    st.info(
        "Computationally designed and ranked primers are **not experimentally validated**. "
        "Proceed to **Primer Ranking and Recommendation** for full Rank 1 explainability, or **Results and Reports** to export CSV/FASTA/TXT/PDF."
    )


def _render_primer_designer_page() -> None:
    _section_banner(
        "Primer Designer (SYBR Green qPCR — No Probe)",
        "Provide a DNA template via manual paste or FASTA upload, configure Primer3 & APER constraints, and run evaluation.",
    )

    btn_c1, btn_c2, btn_c3 = st.columns([1.2, 1.2, 2.0])
    with btn_c1:
        st.button("Load Example Sequence", width="stretch", on_click=_cb_load_example_and_go, args=(False,))
    with btn_c2:
        st.button("Clear Input", width="stretch", on_click=_cb_clear_input)
    with btn_c3:
        st.button("Reset to Default Settings", width="stretch", on_click=_cb_reset_default_params)

    in_col1, in_col2 = st.columns([1.5, 1.0])
    with in_col1:
        if "seq_text_area" not in st.session_state:
            st.session_state["seq_text_area"] = st.session_state["raw_sequence_text"]
        seq_input = st.text_area(
            "Method A: Manual DNA / FASTA Sequence Input",
            height=210,
            key="seq_text_area",
            placeholder="Paste raw DNA sequence (A/T/G/C) or FASTA format starting with '>Sequence_ID'...",
        )
        st.session_state["raw_sequence_text"] = seq_input
    with in_col2:
        uploaded = st.file_uploader(
            "Method B: Upload FASTA or Text File",
            type=["fasta", "fa", "fna", "txt"],
            help="Supports single-record and multi-record FASTA files parsed with Biopython.",
        )
        if uploaded is not None:
            try:
                file_text = uploaded.getvalue().decode("utf-8", errors="replace")
                if file_text != st.session_state.get("_last_uploaded_text"):
                    st.session_state["_last_uploaded_text"] = file_text
                    st.session_state["raw_sequence_text"] = file_text
                    st.session_state["seq_text_area"] = file_text
                    st.rerun()
            except Exception as exc:
                st.error(f"Could not read uploaded file: {exc}")

    # Parse sequence live for summary & multi-FASTA selector
    active_raw = st.session_state.get("raw_sequence_text", "")
    parsed_seq: Optional[ParsedSequence] = None
    if active_raw.strip():
        records, parse_errs = parse_fasta_or_raw(active_raw)
        if parse_errs:
            for e in parse_errs:
                st.error(e)
            st.session_state["active_sequence"] = None
        elif records:
            if len(records) > 1:
                rec_labels = [f"{i+1}. {r[0]} ({len(r[2]):,} bp)" for i, r in enumerate(records)]
                chosen_idx = st.selectbox(
                    f"Multi-record FASTA detected ({len(records)} records) — Select target record:",
                    options=list(range(len(records))),
                    format_func=lambda idx: rec_labels[idx],
                    index=min(st.session_state.get("selected_record_idx", 0), len(records) - 1),
                )
                st.session_state["selected_record_idx"] = chosen_idx
            else:
                chosen_idx = 0
            rec_id, rec_desc, rec_seq = records[chosen_idx]
            min_amp_check = st.session_state.get("p_min_amp", st.session_state["params"].min_amplicon_size)
            parsed_seq, val_errs = validate_sequence_record(
                rec_id, rec_desc, rec_seq, min_amplicon_size=int(min_amp_check)
            )
            st.session_state["active_sequence"] = parsed_seq
            if val_errs:
                for e in val_errs:
                    st.error(e)
            elif parsed_seq is not None:
                _render_sequence_summary_cards(parsed_seq)
    else:
        st.session_state["active_sequence"] = None
        st.info("Paste a DNA sequence, upload a FASTA file, or click **Load Example Sequence** above to begin.")

    st.markdown("### Primer Design & APER Configuration")
    p_def: DesignParameters = st.session_state["params"]

    c1, c2, c3, c4 = st.columns(4)
    with c1:
        min_len = st.number_input("Min Primer Length (bp)", 10, 36, value=p_def.min_primer_len, key="p_min_len", help="Minimum allowed length of forward and reverse primers.")
        opt_len = st.number_input("Optimal Primer Length (bp)", 10, 36, value=p_def.opt_primer_len, key="p_opt_len", help="Target primer length preferred by Primer3.")
        max_len = st.number_input("Max Primer Length (bp)", 10, 36, value=p_def.max_primer_len, key="p_max_len", help="Maximum allowed primer length.")
        max_poly = st.number_input("Max Homopolymer Length", 1, 15, value=p_def.max_homopolymer, key="p_max_poly", help="Maximum consecutive identical nucleotides (e.g., AAAA = 4).")
    with c2:
        min_tm = st.number_input("Min Tm (°C)", 30.0, 90.0, value=p_def.min_tm, step=0.5, key="p_min_tm", help="Minimum Nearest-Neighbor melting temperature.")
        opt_tm = st.number_input("Optimal Tm (°C)", 30.0, 90.0, value=p_def.opt_tm, step=0.5, key="p_opt_tm", help="Target melting temperature.")
        max_tm = st.number_input("Max Tm (°C)", 30.0, 90.0, value=p_def.max_tm, step=0.5, key="p_max_tm", help="Maximum Nearest-Neighbor melting temperature.")
        max_tm_diff = st.number_input("Max ΔTm (°C)", 0.0, 20.0, value=p_def.max_tm_diff, step=0.5, key="p_max_tm_diff", help="Maximum absolute Tm difference between forward and reverse primers.")
    with c3:
        min_gc = st.number_input("Min GC Content (%)", 10.0, 90.0, value=p_def.min_gc, step=1.0, key="p_min_gc", help="Minimum permitted primer GC%.")
        opt_gc = st.number_input("Optimal GC% (Custom Ranking)", 10.0, 90.0, value=p_def.opt_gc, step=1.0, key="p_opt_gc", help="Target GC% used by Primer3 and custom APER suitability scoring.")
        max_gc = st.number_input("Max GC Content (%)", 10.0, 90.0, value=p_def.max_gc, step=1.0, key="p_max_gc", help="Maximum permitted primer GC%.")
        num_cand = st.number_input("Candidate Pairs Requested", 5, MAX_REQUESTED_CANDIDATES, value=p_def.num_candidates, step=5, key="p_num_cand", help="Upper bound requested from Primer3 (Primer3 may return fewer depending on template constraints).")
    with c4:
        min_amp = st.number_input("Min Amplicon Size (bp)", 40, 5000, value=p_def.min_amplicon_size, step=5, key="p_min_amp", help="Minimum qPCR product length.")
        opt_amp = st.number_input("Preferred Amplicon Size (bp)", 40, 5000, value=p_def.opt_amplicon_size, step=5, key="p_opt_amp", help="Preferred product size for Primer3 and APER custom ranking.")
        max_amp = st.number_input("Max Amplicon Size (bp)", 40, 5000, value=p_def.max_amplicon_size, step=5, key="p_max_amp", help="Maximum qPCR product length.")
        top_n = st.number_input("Final Recommended Pairs", 1, 20, value=p_def.top_n, key="p_top_n", help="Maximum number of top ranked pairs highlighted (default 5).")

    with st.expander("Advanced Settings (Thermodynamic Salt Conditions, Structure Thresholds & Regions)"):
        st.caption(
            "Thermodynamic secondary-structure thresholds and melting temperatures depend directly on experimental buffer "
            "conditions (salt, Mg²⁺, dNTPs, and primer concentrations). Defaults match Primer3's documented standard settings."
        )
        a1, a2, a3 = st.columns(3)
        with a1:
            mv_conc = st.number_input("Monovalent Salt [Na+/K+] (mM)", 1.0, 1000.0, value=p_def.mv_conc, step=5.0, key="p_mv_conc", help="Primer3 PRIMER_SALT_MONOVALENT (default 50.0 mM).")
            dv_conc = st.number_input("Divalent Salt [Mg2+] (mM)", 0.0, 50.0, value=p_def.dv_conc, step=0.5, key="p_dv_conc", help="Primer3 PRIMER_SALT_DIVALENT (default 1.5 mM).")
            dntp_conc = st.number_input("dNTP Concentration (mM)", 0.0, 20.0, value=p_def.dntp_conc, step=0.1, key="p_dntp_conc", help="Primer3 PRIMER_DNTP_CONC (default 0.6 mM).")
            dna_conc = st.number_input("Primer Oligo Concentration (nM)", 1.0, 5000.0, value=p_def.dna_conc, step=10.0, key="p_dna_conc", help="Primer3 PRIMER_DNA_CONC (default 50.0 nM).")
        with a2:
            max_hp_tm = st.number_input("Hairpin Max Tm Threshold (°C)", 0.0, 90.0, value=p_def.max_hairpin_tm, step=1.0, key="p_max_hp_tm", help="Primer3 PRIMER_MAX_HAIRPIN_TH (default 47.0°C).")
            max_hd_tm = st.number_input("Self-Dimer (Homodimer) Max Tm (°C)", 0.0, 90.0, value=p_def.max_homodimer_tm, step=1.0, key="p_max_hd_tm", help="Primer3 PRIMER_MAX_SELF_ANY_TH / END_TH (default 47.0°C).")
            max_het_tm = st.number_input("Cross-Dimer (Heterodimer) Max Tm (°C)", 0.0, 90.0, value=p_def.max_heterodimer_tm, step=1.0, key="p_max_het_tm", help="Primer3 PRIMER_PAIR_MAX_COMPL_ANY_TH / END_TH (default 47.0°C).")
            gc_clamp = st.selectbox("3' GC Clamp (bases)", options=[0, 1, 2], index=p_def.gc_clamp, key="p_gc_clamp", help="Required G/C bases at the 3' end (PRIMER_GC_CLAMP).")
        with a3:
            t_start = st.number_input("Optional Target Start (1-based, 0=none)", 0, 50000, value=0 if p_def.target_start is None else p_def.target_start, key="p_target_start", help="1-based start of mandatory target region to flank.")
            t_len = st.number_input("Optional Target Length (bp, 0=none)", 0, 50000, value=0 if p_def.target_length is None else p_def.target_length, key="p_target_len")
            e_start = st.number_input("Optional Excluded Start (1-based, 0=none)", 0, 50000, value=0 if p_def.excluded_start is None else p_def.excluded_start, key="p_excl_start", help="1-based start of region where primers cannot bind.")
            e_len = st.number_input("Optional Excluded Length (bp, 0=none)", 0, 50000, value=0 if p_def.excluded_length is None else p_def.excluded_length, key="p_excl_len")

    current_params = DesignParameters(
        min_primer_len=int(min_len),
        opt_primer_len=int(opt_len),
        max_primer_len=int(max_len),
        min_tm=float(min_tm),
        opt_tm=float(opt_tm),
        max_tm=float(max_tm),
        min_gc=float(min_gc),
        opt_gc=float(opt_gc),
        max_gc=float(max_gc),
        min_amplicon_size=int(min_amp),
        opt_amplicon_size=int(opt_amp),
        max_amplicon_size=int(max_amp),
        max_tm_diff=float(max_tm_diff),
        max_homopolymer=int(max_poly),
        num_candidates=int(num_cand),
        top_n=int(top_n),
        mv_conc=float(mv_conc),
        dv_conc=float(dv_conc),
        dntp_conc=float(dntp_conc),
        dna_conc=float(dna_conc),
        max_hairpin_tm=float(max_hp_tm),
        max_homodimer_tm=float(max_hd_tm),
        max_heterodimer_tm=float(max_het_tm),
        gc_clamp=int(gc_clamp),
        target_start=int(t_start) if t_start > 0 else None,
        target_length=int(t_len) if t_len > 0 else None,
        excluded_start=int(e_start) if e_start > 0 else None,
        excluded_length=int(e_len) if e_len > 0 else None,
    )
    st.session_state["params"] = current_params

    param_errs = validate_design_parameters(current_params, parsed_seq.length if parsed_seq else None)
    for err in param_errs:
        st.error(err)

    run_clicked = st.button(
        "🧬 Design and Evaluate Primers",
        type="primary",
        width="stretch",
        disabled=(parsed_seq is None or len(param_errs) > 0),
    )
    if run_clicked and parsed_seq is not None and not param_errs:
        with st.spinner("Running Primer3 design & APER multi-criteria evaluation..."):
            _execute_full_pipeline(parsed_seq, current_params)

    if st.session_state.get("pipeline_executed") and parsed_seq is not None:
        _render_results_dashboard(parsed_seq)


def _render_sequence_analysis_page() -> None:
    _section_banner(
        "Exploratory Sequence Analysis",
        "Nucleotide composition, GC/AT balance, sliding-window GC profile, and template reverse complement.",
    )
    parsed: Optional[ParsedSequence] = st.session_state.get("active_sequence")
    if not parsed:
        st.warning("No validated DNA template is currently loaded. Please load a sequence on the **Primer Designer** page.")
        return

    _render_sequence_summary_cards(parsed)
    comp = nucleotide_composition_summary(parsed.sequence)

    c1, c2 = st.columns(2)
    with c1:
        st.plotly_chart(plot_nucleotide_bar(comp), width="stretch")
        st.caption("Distribution of individual DNA bases (A, T, G, C, and ambiguous IUPAC characters if present) across the full template.")
    with c2:
        st.plotly_chart(plot_nucleotide_pie(comp), width="stretch")
        st.caption("Relative molar proportion of each nucleotide within the input DNA sequence.")

    c3, c4 = st.columns(2)
    with c3:
        st.plotly_chart(plot_gc_vs_at(comp), width="stretch")
        st.caption(
            f"Overall GC% = {parsed.gc_percent:.2f}% and AT% = {parsed.at_percent:.2f}% (computed over total sequence length {parsed.length:,} bp)."
        )
    with c4:
        max_win = min(300, parsed.length)
        default_win = min(50, max_win)
        win_size = st.slider(
            "Sliding-Window Size (bp)",
            min_value=5,
            max_value=max(5, max_win),
            value=max(5, default_win),
            step=5 if max_win >= 15 else 1,
        )
        pos, gc_vals = compute_sliding_window_gc(parsed.sequence, window_size=win_size, step=max(1, win_size // 10))
        st.plotly_chart(plot_sliding_window_gc(pos, gc_vals, win_size), width="stretch")
        st.caption(
            "Local GC variation highlights regions favorable for primer placement (40–60% GC dotted reference lines) versus AT- or GC-rich domains."
        )

    st.markdown("### Template Sequence & Reverse Complement")
    d1, d2 = st.columns(2)
    with d1:
        st.markdown("**Original Sense Strand (5'→3')**")
        st.text_area("Original Sequence", value=parsed.sequence, height=160, disabled=True, label_visibility="collapsed")
    with d2:
        st.markdown("**Reverse Complement Strand (5'→3')**")
        st.text_area("Reverse Complement", value=compute_reverse_complement(parsed.sequence), height=160, disabled=True, label_visibility="collapsed")


def _render_aper_evaluation_page() -> None:
    _section_banner(
        "Automatic Primer Evaluation (APER) — Candidate Filtering Dashboard",
        "Transparent hard-constraint auditing, rejection diagnostics, and candidate-level inspection.",
    )
    summary: Optional[FilteringSummary] = st.session_state.get("filtering_summary")
    design_res: Optional[PrimerDesignResult] = st.session_state.get("design_result")
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])

    if not summary or not design_res:
        st.warning("Run primer design first on the **Primer Designer** page to inspect APER evaluation results.")
        return

    m1, m2, m3 = st.columns(3)
    with m1:
        _kpi_card("Requested from Primer3", f"{summary.requested_count}", "Configured candidate limit", "navy")
    with m2:
        _kpi_card("Returned by Primer3", f"{summary.returned_count}", f"Duplicates removed: {summary.duplicates_removed}", "cyan")
    with m3:
        _kpi_card("Unique Evaluated (APER)", f"{summary.evaluated_count}", "Denominator for acceptance %")

    st.markdown("<div style='height:8px;'></div>", unsafe_allow_html=True)
    m4, m5, m6 = st.columns(3)
    with m4:
        acc_str = f"{summary.acceptance_rate:.1f}% of unique evaluated" if summary.acceptance_rate is not None else "N/A"
        _kpi_card("Accepted Pairs", f"{summary.accepted_count}", acc_str, "success")
    with m5:
        rej_str = f"{summary.rejection_rate:.1f}% of unique evaluated" if summary.rejection_rate is not None else "N/A"
        _kpi_card("Rejected Pairs", f"{summary.rejected_count}", rej_str, "error")
    with m6:
        _kpi_card("Probe Design", "Disabled", "Internal oligo selection off (0)", "navy")

    st.info(
        "**Important Note on Primer3 vs APER Filtering:** Primer3 applies internal selection constraints before returning candidate pairs, "
        "so candidates rejected internally by Primer3 are summarized only in Primer3's diagnostic fields below (never fabricated). "
        "APER independently evaluates every unique pair returned by Primer3."
    )

    with st.expander("Primer3 Internal Diagnostic Explanations"):
        st.write("**Left Primer Explain:**", design_res.left_explain or "N/A")
        st.write("**Right Primer Explain:**", design_res.right_explain or "N/A")
        st.write("**Pair Explain:**", design_res.pair_explain or "N/A")

    if summary.evaluated_count == 0:
        st.warning("Acceptance and rejection rates are **N/A** because 0 candidates were returned by Primer3.")
        return

    c1, c2 = st.columns(2)
    with c1:
        st.plotly_chart(plot_filtering_funnel(summary, st.session_state["params"].top_n), width="stretch")
    with c2:
        st.plotly_chart(plot_acceptance_rejection_pie(summary), width="stretch")

    st.plotly_chart(plot_rejection_reasons_bar(summary), width="stretch")
    if summary.rejected_count > 0:
        st.caption(
            f"Note: A single rejected candidate may violate multiple constraints simultaneously; therefore, total failure events "
            f"({summary.total_rejection_events}) can exceed the number of rejected candidates ({summary.rejected_count})."
        )

    st.markdown("### All Evaluated Candidates Table")
    filter_choice = st.radio(
        "Filter Evaluated Candidates",
        options=[
            "All candidates",
            "Accepted candidates",
            "Rejected candidates",
            "Candidates with advisory warnings",
        ],
        horizontal=True,
    )
    if filter_choice == "Accepted candidates":
        filtered = [c for c in evaluated if c.status == "Accepted"]
    elif filter_choice == "Rejected candidates":
        filtered = [c for c in evaluated if c.status == "Rejected"]
    elif filter_choice == "Candidates with advisory warnings":
        filtered = [c for c in evaluated if len(c.advisory_warnings) > 0]
    else:
        filtered = evaluated

    st.caption(f"Showing {len(filtered)} of {len(evaluated)} unique evaluated candidate(s).")
    if filtered:
        st.dataframe(candidates_to_dataframe(filtered), width="stretch", hide_index=True)
    else:
        st.info("No candidates match the selected filter.")


def _render_ranking_recommendation_page() -> None:
    _section_banner(
        "Primer Ranking & Explainable Recommendation (APER)",
        "Transparent multi-criteria quality scoring, deterministic Rank 1 explanation, and ranking sensitivity analysis.",
    )
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])
    ranked: List[EvaluatedCandidate] = st.session_state.get("ranked_candidates", [])
    top_candidates: List[EvaluatedCandidate] = st.session_state.get("top_candidates", [])
    explanation: Optional[RecommendationExplanation] = st.session_state.get("recommendation")

    if not st.session_state.get("pipeline_executed"):
        st.warning("Run primer design first on the **Primer Designer** page.")
        return
    if not ranked or not explanation:
        st.error("No accepted primer pairs are available to rank or recommend. Review hard-constraint rejections in **Automatic Primer Evaluation**.")
        return

    st.warning(
        "**Scientific Transparency Notice:** The APER quality score ($0–100$) is a deterministic computational suitability metric "
        "computed from configurable academic preference weights. It is **not** a trained machine learning confidence, a probability "
        "of PCR success, or a substitute for wet-lab experimental validation."
    )

    # Ranking Mode & Weight Controls
    with st.expander("Ranking Method & Custom APER Weight Controls (Recalculates Without Re-running Primer3)", expanded=True):
        new_mode = st.radio(
            "Select Ranking Method",
            options=["primer3", "aper_weighted"],
            format_func=lambda x: "Mode A: Native Primer3 Penalty (Default, ascending)" if x == "primer3" else "Mode B: APER Weighted Quality Score (descending)",
            index=0 if st.session_state["ranking_mode"] == "primer3" else 1,
            key="ranking_page_mode_radio",
        )
        st.latex(r"\mathrm{Quality\ Score} = 100 \times \sum_{i=1}^{7} w_i \, s_i \quad \left(\sum w_i = 1,\; s_i \in [0,1]\right)")

        w_def: APERWeights = st.session_state["weights"]
        wc1, wc2, wc3, wc4 = st.columns(4)
        with wc1:
            w_tm_suit = st.slider("Tm Suitability (%)", 0, 100, int(round(w_def.tm_suitability * 100)), key="w_tm_suit")
            w_tm_comp = st.slider("ΔTm Compatibility (%)", 0, 100, int(round(w_def.tm_compatibility * 100)), key="w_tm_comp")
        with wc2:
            w_gc_suit = st.slider("GC Content Suitability (%)", 0, 100, int(round(w_def.gc_suitability * 100)), key="w_gc_suit")
            w_amp_suit = st.slider("Amplicon Size Suitability (%)", 0, 100, int(round(w_def.amplicon_suitability * 100)), key="w_amp_suit")
        with wc3:
            w_hp_qual = st.slider("Hairpin Quality (%)", 0, 100, int(round(w_def.hairpin_quality * 100)), key="w_hp_qual")
            w_hd_qual = st.slider("Homodimer Quality (%)", 0, 100, int(round(w_def.homodimer_quality * 100)), key="w_hd_qual")
        with wc4:
            w_het_qual = st.slider("Heterodimer Quality (%)", 0, 100, int(round(w_def.heterodimer_quality * 100)), key="w_het_qual")
            raw_sum = w_tm_suit + w_tm_comp + w_gc_suit + w_amp_suit + w_hp_qual + w_hd_qual + w_het_qual
            st.metric("Raw Weight Sum", f"{raw_sum}%", "Auto-normalized to 100%" if raw_sum != 100 and raw_sum > 0 else "Exact 100%")

        b1, b2 = st.columns(2)
        with b1:
            if st.button("🔄 Recalculate Ranking", type="primary", width="stretch", disabled=(raw_sum <= 0)):
                st.session_state["ranking_mode"] = new_mode
                st.session_state["weights"] = APERWeights(
                    tm_suitability=w_tm_suit / 100.0,
                    tm_compatibility=w_tm_comp / 100.0,
                    gc_suitability=w_gc_suit / 100.0,
                    amplicon_suitability=w_amp_suit / 100.0,
                    hairpin_quality=w_hp_qual / 100.0,
                    homodimer_quality=w_hd_qual / 100.0,
                    heterodimer_quality=w_het_qual / 100.0,
                )
                _recalculate_scoring_and_ranking()
                st.rerun()
        with b2:
            st.button("Reset Default Weights", width="stretch", on_click=_cb_reset_default_weights)

        if raw_sum <= 0:
            st.error("At least one criterion weight must be greater than zero.")

    # Refresh after potential rerun
    ranked = st.session_state["ranked_candidates"]
    top_candidates = st.session_state["top_candidates"]
    explanation = st.session_state["recommendation"]
    best = explanation.recommended_candidate
    mode_txt = "Native Primer3 Penalty" if explanation.ranking_mode == "primer3" else "APER Weighted Quality Score"
    aper_disp = f"{best.aper_score:.2f} / 100" if best.aper_score is not None else "Unavailable"

    # Recommended Primer Card
    st.markdown("### Recommended Primer Pair (Rank 1)")
    st.markdown(
        f"""
        <div class="recommended-card">
            <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
                <div>
                    <span class="badge badge-accepted">RANK 1 RECOMMENDED</span>
                    <span class="badge badge-info">{best.candidate_id}</span>
                    <span class="badge badge-info">Mode: {mode_txt}</span>
                </div>
                <div style="font-weight:700;color:#0F172A;">
                    Primer3 Penalty: {best.primer3_pair_penalty:.4f} &nbsp;|&nbsp; APER Score: {aper_disp}
                </div>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    rc1, rc2 = st.columns(2)
    with rc1:
        st.markdown("**Forward Primer (5'→3')**")
        st.markdown(f"<div class='primer-seq-box'>{best.forward_seq}</div>", unsafe_allow_html=True)
        st.caption(
            f"Length: {best.forward_len} bp | Tm: {best.forward_tm:.2f}°C | GC: {best.forward_gc:.1f}% | "
            f"Pos (1-based): {best.forward_start_1}–{best.forward_end_1} | Hairpin: "
            f"{f'{best.forward_hairpin.tm_c:.1f}°C' if best.forward_hairpin.structure_found else 'None'} | "
            f"Homodimer: {f'{best.forward_homodimer.tm_c:.1f}°C' if best.forward_homodimer.structure_found else 'None'}"
        )
    with rc2:
        st.markdown("**Reverse Primer (5'→3')**")
        st.markdown(f"<div class='primer-seq-box'>{best.reverse_seq}</div>", unsafe_allow_html=True)
        st.caption(
            f"Length: {best.reverse_len} bp | Tm: {best.reverse_tm:.2f}°C | GC: {best.reverse_gc:.1f}% | "
            f"Pos (1-based): {best.reverse_start_1}–{best.reverse_end_1} | Hairpin: "
            f"{f'{best.reverse_hairpin.tm_c:.1f}°C' if best.reverse_hairpin.structure_found else 'None'} | "
            f"Homodimer: {f'{best.reverse_homodimer.tm_c:.1f}°C' if best.reverse_homodimer.structure_found else 'None'}"
        )

    st.write(
        f"**Pair Metrics:** Amplicon = `{best.amplicon_len} bp` | ΔTm = `{best.delta_tm:.2f}°C` | "
        f"Heterodimer = `{f'{best.heterodimer.tm_c:.1f}°C (ΔG={best.heterodimer.dg_kcal_mol:.2f} kcal/mol)' if best.heterodimer.structure_found else 'No predicted heterodimer'}` | "
        f"Local Template Matches (Fwd/Rev) = `{best.specificity.forward_match_count}/{best.specificity.reverse_match_count}`"
    )
    if best.advisory_warnings:
        for w in best.advisory_warnings:
            st.warning(w)

    st.markdown("### Why Was This Primer Pair Selected?")
    st.success(explanation.summary_paragraph)
    with st.expander("Detailed Criterion-by-Criterion Scientific Rationale", expanded=True):
        for bp in explanation.bullet_points:
            st.markdown(f"- {bp}")
    if explanation.comparison_with_rank2:
        st.info(f"**Comparison with Rank 2:** {explanation.comparison_with_rank2}")

    # Explainability visualizations
    st.markdown("### Explainable Scoring & Ranking Visualizations")
    v1, v2 = st.columns(2)
    with v1:
        st.plotly_chart(plot_quality_contribution_bar(explanation.breakdown_rows, best.candidate_id), width="stretch")
    with v2:
        st.plotly_chart(plot_top_ranking_bar(top_candidates, explanation.ranking_mode), width="stretch")

    breakdown_df = pd.DataFrame(
        [
            {
                "Criterion": r.criterion_label,
                "Raw Measured Value": r.raw_value,
                "Normalized Score (0–1)": r.normalized_score,
                "Weight (%)": r.weight_percent,
                "Weighted Contribution (pts)": r.weighted_contribution,
            }
            for r in explanation.breakdown_rows
        ]
    )
    st.dataframe(breakdown_df, width="stretch", hide_index=True)

    v3, v4 = st.columns(2)
    with v3:
        st.plotly_chart(plot_multicriteria_radar(top_candidates), width="stretch")
    with v4:
        st.plotly_chart(plot_quality_heatmap(top_candidates), width="stretch")

    # Ranking Sensitivity Analysis
    st.markdown("### Ranking Sensitivity Analysis")
    st.caption(
        "Sensitivity analysis tests how changing custom computational preference weights shifts the Rank 1 recommendation "
        "among accepted candidates. This evaluates ranking robustness under preference changes—it is not experimental validation."
    )
    scenarios = {
        "Current Configured Weights": st.session_state["weights"],
        "Tm-Prioritized Profile (Tm 35%, ΔTm 25%)": APERWeights(0.35, 0.25, 0.10, 0.05, 0.10, 0.05, 0.10),
        "Thermodynamic-Strict Profile (HP 25%, HD 20%, Het 25%)": APERWeights(0.10, 0.10, 0.05, 0.05, 0.25, 0.20, 0.25),
        "Amplicon & GC-Focused Profile (GC 30%, Amp 30%)": APERWeights(0.10, 0.10, 0.30, 0.30, 0.07, 0.06, 0.07),
    }
    sens_rows = []
    # Compute scores on lightweight copies so live session state isn't mutated
    from copy import deepcopy
    for label, w_prof in scenarios.items():
        pool_copy = deepcopy([c for c in evaluated if c.status == "Accepted"])
        score_all_candidates(pool_copy, st.session_state["params"], w_prof)
        ranked_p, _ = rank_accepted_candidates(pool_copy, mode="aper_weighted", top_n=1)
        winner = ranked_p[0] if ranked_p else None
        sens_rows.append(
            {
                "Preference Profile": label,
                "Rank 1 Candidate": winner.candidate_id if winner else "N/A",
                "APER Score": winner.aper_score if winner else None,
                "Primer3 Penalty": winner.primer3_pair_penalty if winner else None,
                "Amplicon (bp)": winner.amplicon_len if winner else None,
            }
        )
    st.dataframe(pd.DataFrame(sens_rows), width="stretch", hide_index=True)


def _render_thermodynamic_page() -> None:
    _section_banner(
        "Thermodynamic Analysis",
        "Nearest-Neighbor melting temperatures, hairpin, homodimer, and heterodimer energetics (Primer3-py).",
    )
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])
    ranked: List[EvaluatedCandidate] = st.session_state.get("ranked_candidates", [])
    top_candidates: List[EvaluatedCandidate] = st.session_state.get("top_candidates", [])
    params: DesignParameters = st.session_state["params"]

    if not evaluated:
        st.warning("Run primer design first on the **Primer Designer** page.")
        return

    pool = ranked if ranked else evaluated
    sel_id = st.selectbox(
        "Select Candidate for Detailed Thermodynamic Inspection",
        options=[c.candidate_id for c in pool],
        index=0,
    )
    cand = _get_candidate_by_id(pool, sel_id)

    if cand:
        f_col, r_col, p_col = st.columns(3)
        with f_col:
            st.markdown("#### Forward Primer")
            st.code(cand.forward_seq, language=None)
            st.write(f"- **Length:** {cand.forward_len} bp ({'Pass' if params.min_primer_len <= cand.forward_len <= params.max_primer_len else 'Fail'})")
            st.write(f"- **GC Content:** {cand.forward_gc:.2f}% ({'Pass' if params.min_gc <= cand.forward_gc <= params.max_gc else 'Fail'})")
            st.write(f"- **Nearest-Neighbor Tm:** {cand.forward_tm:.2f}°C")
            st.write(f"- **Wallace Approx Tm:** {cand.forward_wallace_tm:.1f}°C *(educational only)*")
            st.write(
                f"- **Hairpin:** {'Found' if cand.forward_hairpin.structure_found else 'None'} | "
                f"Tm={cand.forward_hairpin.tm_c:.2f}°C, ΔG={cand.forward_hairpin.dg_kcal_mol:.3f} kcal/mol "
                f"({'Pass' if not cand.forward_hairpin.structure_found or cand.forward_hairpin.tm_c <= params.max_hairpin_tm else 'Fail'})"
            )
            st.write(
                f"- **Homodimer:** {'Found' if cand.forward_homodimer.structure_found else 'None'} | "
                f"Tm={cand.forward_homodimer.tm_c:.2f}°C, ΔG={cand.forward_homodimer.dg_kcal_mol:.3f} kcal/mol "
                f"({'Pass' if not cand.forward_homodimer.structure_found or cand.forward_homodimer.tm_c <= params.max_homodimer_tm else 'Fail'})"
            )
            if cand.forward_hairpin.ascii_structure:
                st.caption("Forward Hairpin Structure (Primer3):")
                st.code(cand.forward_hairpin.ascii_structure, language=None)
            if cand.forward_homodimer.ascii_structure:
                st.caption("Forward Homodimer Structure (Primer3):")
                st.code(cand.forward_homodimer.ascii_structure, language=None)

        with r_col:
            st.markdown("#### Reverse Primer")
            st.code(cand.reverse_seq, language=None)
            st.write(f"- **Length:** {cand.reverse_len} bp ({'Pass' if params.min_primer_len <= cand.reverse_len <= params.max_primer_len else 'Fail'})")
            st.write(f"- **GC Content:** {cand.reverse_gc:.2f}% ({'Pass' if params.min_gc <= cand.reverse_gc <= params.max_gc else 'Fail'})")
            st.write(f"- **Nearest-Neighbor Tm:** {cand.reverse_tm:.2f}°C")
            st.write(f"- **Wallace Approx Tm:** {cand.reverse_wallace_tm:.1f}°C *(educational only)*")
            st.write(
                f"- **Hairpin:** {'Found' if cand.reverse_hairpin.structure_found else 'None'} | "
                f"Tm={cand.reverse_hairpin.tm_c:.2f}°C, ΔG={cand.reverse_hairpin.dg_kcal_mol:.3f} kcal/mol "
                f"({'Pass' if not cand.reverse_hairpin.structure_found or cand.reverse_hairpin.tm_c <= params.max_hairpin_tm else 'Fail'})"
            )
            st.write(
                f"- **Homodimer:** {'Found' if cand.reverse_homodimer.structure_found else 'None'} | "
                f"Tm={cand.reverse_homodimer.tm_c:.2f}°C, ΔG={cand.reverse_homodimer.dg_kcal_mol:.3f} kcal/mol "
                f"({'Pass' if not cand.reverse_homodimer.structure_found or cand.reverse_homodimer.tm_c <= params.max_homodimer_tm else 'Fail'})"
            )
            if cand.reverse_hairpin.ascii_structure:
                st.caption("Reverse Hairpin Structure (Primer3):")
                st.code(cand.reverse_hairpin.ascii_structure, language=None)
            if cand.reverse_homodimer.ascii_structure:
                st.caption("Reverse Homodimer Structure (Primer3):")
                st.code(cand.reverse_homodimer.ascii_structure, language=None)

        with p_col:
            st.markdown("#### Primer Pair Summary")
            badge_cls = "badge-accepted" if cand.status == "Accepted" else "badge-rejected"
            st.markdown(f"<span class='badge {badge_cls}'>{cand.status.upper()}</span>", unsafe_allow_html=True)
            st.write(f"- **ΔTm:** {cand.delta_tm:.2f}°C (limit ≤ {params.max_tm_diff:.1f}°C)")
            st.write(f"- **Amplicon Size:** {cand.amplicon_len} bp")
            st.write(f"- **Primer3 Pair Penalty:** {cand.primer3_pair_penalty:.4f}")
            st.write(f"- **APER Score:** {f'{cand.aper_score:.2f}/100' if cand.aper_score is not None else 'N/A'}")
            st.write(
                f"- **Heterodimer:** {'Found' if cand.heterodimer.structure_found else 'None'} | "
                f"Tm={cand.heterodimer.tm_c:.2f}°C, ΔG={cand.heterodimer.dg_kcal_mol:.3f} kcal/mol, "
                f"ΔH={cand.heterodimer.dh_kcal_mol:.3f} kcal/mol, ΔS={cand.heterodimer.ds_cal_mol_k:.2f} cal/(mol·K)"
            )
            if cand.heterodimer.ascii_structure:
                st.caption("Pair Heterodimer Alignment (Primer3):")
                st.code(cand.heterodimer.ascii_structure, language=None)

        st.caption(
            "Units Note: Primer3-py computes ΔG and ΔH in cal/mol and ΔS in cal/(mol·K); displayed ΔG and ΔH values are divided by 1,000 to report kcal/mol. "
            "Constraint indicators reflect computational cutoff satisfaction, not experimental success guarantees."
        )

    chart_pool = top_candidates if top_candidates else evaluated[:10]
    if chart_pool:
        st.markdown("### Comparative Thermodynamic Charts")
        g1, g2 = st.columns(2)
        with g1:
            st.plotly_chart(plot_tm_comparison(chart_pool), width="stretch")
        with g2:
            st.plotly_chart(plot_gc_comparison(chart_pool), width="stretch")
        g3, g4 = st.columns(2)
        with g3:
            st.plotly_chart(plot_amplicon_lengths(chart_pool), width="stretch")
        with g4:
            st.plotly_chart(plot_penalties_and_aper(chart_pool), width="stretch")
        g5, g6 = st.columns(2)
        with g5:
            st.plotly_chart(plot_thermo_structures_comparison(chart_pool, "hairpin"), width="stretch")
        with g6:
            st.plotly_chart(plot_thermo_structures_comparison(chart_pool, "homodimer"), width="stretch")
        st.plotly_chart(plot_thermo_structures_comparison(chart_pool, "heterodimer"), width="stretch")


def _render_specificity_page() -> None:
    _section_banner(
        "Specificity Check (Local Template Screening & External Primer-BLAST)",
        "Exact-match binding evaluation within the submitted DNA template and guidance for genome-wide BLAST checking.",
    )
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])
    ranked: List[EvaluatedCandidate] = st.session_state.get("ranked_candidates", [])
    if not evaluated:
        st.warning("Run primer design first on the **Primer Designer** page.")
        return

    st.info(
        "**Scope Distinction:** The table below checks exact binding matches (including reverse-complement orientation for the reverse primer) "
        "**within your submitted DNA template only**. Genome-wide specificity against an entire organism genome or transcriptome requires "
        "running an external database alignment such as **NCBI Primer-BLAST**."
    )
    st.markdown(
        "🔗 **External Verification Tool:** [Open Official NCBI Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/)"
    )

    pool = ranked[:10] if ranked else evaluated[:10]
    rows = []
    for c in pool:
        rows.append(
            {
                "Rank": c.rank if c.rank else "-",
                "ID": c.candidate_id,
                "Fwd_Matches": c.specificity.forward_match_count,
                "Fwd_Pos_1based": ", ".join(str(p + 1) for p in c.specificity.forward_match_positions_0),
                "Rev_Matches": c.specificity.reverse_match_count,
                "Rev_Pos_1based": ", ".join(str(p + 1) for p in c.specificity.reverse_match_positions_0),
                "Alt_Amplicons": len(c.specificity.alternative_amplicons),
                "Local_Summary": c.specificity.summary_note,
            }
        )
    st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)

    sel_cid = st.selectbox("Copy Primer Sequences for NCBI Primer-BLAST", options=[c.candidate_id for c in pool])
    sel = _get_candidate_by_id(pool, sel_cid)
    if sel:
        c1, c2 = st.columns(2)
        with c1:
            st.markdown("**Forward Primer (5'→3')**")
            st.code(sel.forward_seq, language=None)
        with c2:
            st.markdown("**Reverse Primer (5'→3')**")
            st.code(sel.reverse_seq, language=None)


def _render_reports_page() -> None:
    _section_banner(
        "Results & Downloadable Scientific Reports",
        "Export full evaluation datasets, primer FASTA files, plain-text summaries, and publication-ready PDF reports.",
    )
    parsed: Optional[ParsedSequence] = st.session_state.get("active_sequence")
    summary: Optional[FilteringSummary] = st.session_state.get("filtering_summary")
    evaluated: List[EvaluatedCandidate] = st.session_state.get("evaluated_candidates", [])
    top_candidates: List[EvaluatedCandidate] = st.session_state.get("top_candidates", [])
    explanation: Optional[RecommendationExplanation] = st.session_state.get("recommendation")
    params: DesignParameters = st.session_state["params"]
    weights: APERWeights = st.session_state["weights"]
    mode: RankingMode = st.session_state["ranking_mode"]

    if not parsed or not summary:
        st.warning("Run primer design first on the **Primer Designer** page to generate downloadable reports.")
        return

    meta = {
        "students": st.session_state.get("student_names", DEFAULT_STUDENT_NAMES),
        "supervisor": st.session_state.get("supervisor_name", DEFAULT_SUPERVISOR_NAME),
        "year": st.session_state.get("academic_year", DEFAULT_ACADEMIC_YEAR),
    }

    c1, c2, c3 = st.columns(3)
    with c1:
        st.download_button(
            "📥 All Candidates (CSV)",
            data=generate_csv_bytes(evaluated),
            file_name=f"{parsed.identifier}_all_evaluated_candidates.csv",
            mime="text/csv",
            width="stretch",
        )
        st.download_button(
            "📥 Top 5 Pairs (CSV)",
            data=generate_csv_bytes(top_candidates),
            file_name=f"{parsed.identifier}_top_recommended_primers.csv",
            mime="text/csv",
            width="stretch",
            disabled=(len(top_candidates) == 0),
        )
    with c2:
        st.download_button(
            "🧬 Top Primers (FASTA)",
            data=generate_primers_fasta(top_candidates, parsed.identifier),
            file_name=f"{parsed.identifier}_top_primers.fasta",
            mime="text/plain",
            width="stretch",
            disabled=(len(top_candidates) == 0),
        )
        txt_bytes = generate_txt_report(parsed, params, weights, summary, top_candidates, explanation, mode, meta)
        st.download_button(
            "📄 Full Report (TXT)",
            data=txt_bytes,
            file_name=f"{parsed.identifier}_primerlab_report.txt",
            mime="text/plain",
            width="stretch",
        )
    with c3:
        pdf_bytes = generate_pdf_report(parsed, params, weights, summary, top_candidates, explanation, mode, meta)
        st.download_button(
            "📑 Scientific Report (PDF)",
            data=pdf_bytes,
            file_name=f"{parsed.identifier}_primerlab_scientific_report.pdf",
            mime="application/pdf",
            type="primary",
            width="stretch",
        )

    st.markdown("### Text Report Preview")
    st.text_area("Report Preview", value=txt_bytes.decode("utf-8"), height=360, label_visibility="collapsed")


def _render_scientific_guide_page() -> None:
    _section_banner(
        "Scientific Guide & English–Arabic Glossary",
        "Core molecular biology, Nearest-Neighbor thermodynamics, APER multi-criteria scoring, and bilingual terminology.",
    )
    col1, col2 = st.columns([1.4, 1.0])
    with col1:
        st.markdown("### qPCR & Computational Primer Design Concepts")
        for title, body in SCIENTIFIC_GUIDE_TOPICS:
            with st.expander(title, expanded=False):
                st.markdown(body)
    with col2:
        st.markdown("### English–Arabic Scientific Glossary (قاموس المصطلحات العلمية)")
        search_q = st.text_input("Filter glossary terms (English or Arabic)", placeholder="e.g., hairpin, Tm, صبغة...")
        glossary_df = pd.DataFrame(ENGLISH_ARABIC_GLOSSARY)
        if search_q.strip():
            mask = (
                glossary_df["english"].str.contains(search_q, case=False, na=False)
                | glossary_df["arabic"].str.contains(search_q, case=False, na=False)
                | glossary_df["definition"].str.contains(search_q, case=False, na=False)
            )
            glossary_df = glossary_df[mask]
        glossary_df.columns = ["English Term", "Arabic Term (المصطلح العربي)", "Scientific Definition"]
        st.dataframe(glossary_df, width="stretch", hide_index=True, height=620)


def _render_about_page() -> None:
    _section_banner(
        "About the Project",
        "Academic affiliation, primary scientific contribution, limitations disclaimer, and verified literature references.",
    )
    st.markdown(
        f"""
        **Project Title:** {APP_NAME} — Advanced qPCR Primer Design, Automatic Evaluation, and Intelligent Ranking Platform  
        **Institution:** {INSTITUTION}  
        **College:** {COLLEGE}  
        **Department:** {DEPARTMENT}  
        **Academic Level:** {ACADEMIC_LEVEL}  
        **Student Name(s):** {st.session_state['student_names']}  
        **Supervisor:** {st.session_state['supervisor_name']}  
        **Academic Year:** {st.session_state['academic_year']}
        """
    )

    st.markdown("### Project Contribution & Methodology")
    st.markdown(
        """
        The primary contribution of PrimerLab is the end-to-end integration of:
        - **Real Primer3-py computational primer design** configured strictly for dye-based qPCR (probe design disabled).
        - **Automated scientific property extraction** (Nearest-Neighbor $T_m$, GC%, coordinates, hairpin, homodimer, heterodimer, and local exact-match screening).
        - **Hard-constraint filtering** with complete multi-reason rejection diagnostics and separate advisory notices.
        - **Transparent multi-criteria ranking (APER)** offering both native Primer3 penalty ranking and configurable normalized weighted scoring.
        - **Deterministic explainable recommendations** linking Rank 1 selection and Rank 2 comparisons directly to measured biophysical properties.
        - **Interactive Plotly visualizations** and **downloadable CSV, FASTA, TXT, and ReportLab PDF reports**.
        """
    )

    st.warning(
        "**Scientific Disclaimer:** This application is intended for academic and research purposes. Computational primer "
        "design and quality ranking do not guarantee experimental amplification efficiency or specificity. All primer pairs "
        "require appropriate experimental validation. Custom evaluation weights are configurable computational preferences rather "
        "than experimentally validated predictors of qPCR success."
    )

    st.markdown("### Verified Scientific References")
    for idx, ref in enumerate(VERIFIED_REFERENCES, start=1):
        st.markdown(f"**[{idx}]** {ref['authors']}. *{ref['title']}*. {ref['venue']}. [{ref['url']}]({ref['url']})")


def main() -> None:
    _load_css()
    _init_session_state()
    _render_sidebar()

    page = st.session_state["nav_page"]
    if page == "Home":
        _render_home_page()
    elif page == "Primer Designer":
        _render_primer_designer_page()
    elif page == "Sequence Analysis":
        _render_sequence_analysis_page()
    elif page == "Automatic Primer Evaluation":
        _render_aper_evaluation_page()
    elif page == "Primer Ranking and Recommendation":
        _render_ranking_recommendation_page()
    elif page == "Thermodynamic Analysis":
        _render_thermodynamic_page()
    elif page == "Specificity Check":
        _render_specificity_page()
    elif page == "Results and Reports":
        _render_reports_page()
    elif page == "Scientific Guide":
        _render_scientific_guide_page()
    elif page == "About the Project":
        _render_about_page()


if __name__ == "__main__":
    main()
