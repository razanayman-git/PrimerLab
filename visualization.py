"""Interactive Plotly scientific visualizations and HTML sequence alignment helpers."""

import html
from typing import Dict, List, Optional

import plotly.graph_objects as go

from modules.config import COLORS, CRITERION_LABELS
from modules.primer_evaluation import EvaluatedCandidate
from modules.primer_filtering import FilteringSummary
from modules.primer_ranking import RankingMode
from modules.recommendation_engine import CriterionBreakdownRow

PLOTLY_TEMPLATE = "plotly_white"


def _base_layout(fig: go.Figure, title: str, height: int = 390) -> go.Figure:
    fig.update_layout(
        title=dict(
            text=title,
            font=dict(size=14, color=COLORS["navy"], family="sans-serif"),
            x=0.01,
            xanchor="left",
            y=0.96,
        ),
        template=PLOTLY_TEMPLATE,
        height=height,
        margin=dict(l=52, r=42, t=68, b=64),
        font=dict(color=COLORS["navy"], size=11),
        paper_bgcolor="#FFFFFF",
        plot_bgcolor="#FFFFFF",
        legend=dict(orientation="h", yanchor="top", y=-0.22, xanchor="center", x=0.5),
    )
    fig.update_xaxes(automargin=True)
    fig.update_yaxes(automargin=True)
    return fig


def plot_nucleotide_bar(comp: Dict[str, float]) -> go.Figure:
    bases = ["A", "T", "G", "C"]
    counts = [comp["A"], comp["T"], comp["G"], comp["C"]]
    colors = ["#0D9488", "#06B6D4", "#0F172A", "#2563EB"]
    if comp.get("Ambiguous", 0) > 0:
        bases.append("Ambiguous (IUPAC)")
        counts.append(comp["Ambiguous"])
        colors.append(COLORS["warning"])

    fig = go.Figure(
        data=[
            go.Bar(
                x=bases,
                y=counts,
                marker_color=colors,
                text=[f"{int(v):,}" for v in counts],
                textposition="outside",
            )
        ]
    )
    fig.update_yaxes(title_text="Nucleotide Count (bp)")
    return _base_layout(fig, "Nucleotide Composition (Counts)")


def plot_nucleotide_pie(comp: Dict[str, float]) -> go.Figure:
    labels = ["Adenine (A)", "Thymine (T)", "Guanine (G)", "Cytosine (C)"]
    values = [comp["A"], comp["T"], comp["G"], comp["C"]]
    colors = ["#0D9488", "#06B6D4", "#0F172A", "#2563EB"]
    if comp.get("Ambiguous", 0) > 0:
        labels.append("Ambiguous (IUPAC)")
        values.append(comp["Ambiguous"])
        colors.append(COLORS["warning"])

    fig = go.Figure(
        data=[
            go.Pie(
                labels=labels,
                values=values,
                hole=0.38,
                marker=dict(colors=colors),
                textinfo="label+percent",
            )
        ]
    )
    return _base_layout(fig, "Nucleotide Proportion (%)")


def plot_gc_vs_at(comp: Dict[str, float]) -> go.Figure:
    labels = ["GC Content (%)", "AT Content (%)"]
    values = [round(comp["GC_percent"], 2), round(comp["AT_percent"], 2)]
    colors = [COLORS["teal"], COLORS["cyan"]]
    if comp.get("Ambiguous", 0) > 0 and comp.get("length", 0) > 0:
        amb_pct = round((comp["Ambiguous"] / comp["length"]) * 100.0, 2)
        labels.append("Ambiguous (%)")
        values.append(amb_pct)
        colors.append(COLORS["warning"])

    fig = go.Figure(
        data=[
            go.Bar(
                x=labels,
                y=values,
                marker_color=colors,
                text=[f"{v:.2f}%" for v in values],
                textposition="outside",
            )
        ]
    )
    fig.update_yaxes(title_text="Percentage (%)", range=[0, 105])
    return _base_layout(fig, "GC vs AT Content (%)")


def plot_sliding_window_gc(positions: List[int], gc_values: List[float], window_size: int) -> go.Figure:
    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=positions,
            y=gc_values,
            mode="lines",
            name="Sliding GC%",
            line=dict(color=COLORS["teal"], width=2.4),
            fill="tozeroy",
            fillcolor="rgba(13, 148, 136, 0.12)",
        )
    )
    fig.add_hline(y=40, line_dash="dot", line_color=COLORS["warning"], annotation_text="40% GC")
    fig.add_hline(y=60, line_dash="dot", line_color=COLORS["warning"], annotation_text="60% GC")
    fig.update_xaxes(title_text="Template Center Position (1-based bp)")
    fig.update_yaxes(title_text="GC Content (%)", range=[0, 100])
    return _base_layout(fig, f"Sliding-Window GC Profile (Window = {window_size} bp)")


def plot_primer_binding_map(template_length: int, candidate: EvaluatedCandidate) -> go.Figure:
    """Interactive DNA template map showing Forward (teal), Reverse (blue), Amplicon (light green), and 5'->3' arrows."""
    fig = go.Figure()

    # Template DNA backbone
    fig.add_shape(
        type="line",
        x0=1,
        y0=0.5,
        x1=template_length,
        y1=0.5,
        line=dict(color=COLORS["navy"], width=4),
    )

    # Amplicon highlight region
    fig.add_shape(
        type="rect",
        x0=candidate.forward_start_1,
        y0=0.35,
        x1=candidate.reverse_end_1,
        y1=0.65,
        fillcolor=COLORS["amplicon_green"],
        opacity=0.65,
        line=dict(color=COLORS["success"], width=1.5),
    )

    # Forward primer bar (teal) above backbone
    fig.add_shape(
        type="rect",
        x0=candidate.forward_start_1,
        y0=0.68,
        x1=candidate.forward_end_1,
        y1=0.86,
        fillcolor=COLORS["teal"],
        line=dict(color=COLORS["navy"], width=1),
    )

    # Reverse primer bar (blue) below backbone
    fig.add_shape(
        type="rect",
        x0=candidate.reverse_start_1,
        y0=0.14,
        x1=candidate.reverse_end_1,
        y1=0.32,
        fillcolor=COLORS["blue"],
        line=dict(color=COLORS["navy"], width=1),
    )

    # Directional arrows (Forward points right -> toward Reverse; Reverse points left <- toward Forward)
    fwd_mid = (candidate.forward_start_1 + candidate.forward_end_1) / 2.0
    rev_mid = (candidate.reverse_start_1 + candidate.reverse_end_1) / 2.0
    amp_mid = (candidate.forward_start_1 + candidate.reverse_end_1) / 2.0

    # Forward arrow
    fig.add_annotation(
        x=min(template_length, candidate.forward_end_1 + max(8, int(template_length * 0.03))),
        y=0.77,
        ax=candidate.forward_start_1,
        ay=0.77,
        xref="x",
        yref="y",
        axref="x",
        ayref="y",
        showarrow=True,
        arrowhead=3,
        arrowsize=1.3,
        arrowwidth=2.2,
        arrowcolor=COLORS["teal"],
    )
    fig.add_annotation(
        x=fwd_mid,
        y=0.95,
        text=(
            f"<b>Forward Primer (5'→3')</b><br>"
            f"Pos: {candidate.forward_start_1}–{candidate.forward_end_1} ({candidate.forward_len} bp)"
        ),
        showarrow=False,
        font=dict(size=11, color=COLORS["teal"]),
    )

    # Reverse arrow (pointing left toward forward primer)
    fig.add_annotation(
        x=max(1, candidate.reverse_start_1 - max(8, int(template_length * 0.03))),
        y=0.23,
        ax=candidate.reverse_end_1,
        ay=0.23,
        xref="x",
        yref="y",
        axref="x",
        ayref="y",
        showarrow=True,
        arrowhead=3,
        arrowsize=1.3,
        arrowwidth=2.2,
        arrowcolor=COLORS["blue"],
    )
    fig.add_annotation(
        x=rev_mid,
        y=0.05,
        text=(
            f"<b>Reverse Primer (3'←5' binding; shown 5'→3')</b><br>"
            f"Pos: {candidate.reverse_start_1}–{candidate.reverse_end_1} ({candidate.reverse_len} bp)"
        ),
        showarrow=False,
        font=dict(size=11, color=COLORS["blue"]),
    )

    # Amplicon label
    fig.add_annotation(
        x=amp_mid,
        y=0.50,
        text=f"<b>Amplicon: {candidate.amplicon_len} bp</b>",
        showarrow=False,
        font=dict(size=12, color=COLORS["navy"]),
    )

    # Hover points for interactive inspection
    fig.add_trace(
        go.Scatter(
            x=[fwd_mid, amp_mid, rev_mid],
            y=[0.77, 0.50, 0.23],
            mode="markers",
            marker=dict(size=12, opacity=0),
            hovertext=[
                f"Forward: 5'-{candidate.forward_seq}-3'<br>1-based: {candidate.forward_start_1}–{candidate.forward_end_1}<br>0-based: {candidate.forward_start_0}–{candidate.forward_end_0}<br>Tm: {candidate.forward_tm}°C | GC: {candidate.forward_gc}%",
                f"Amplicon: {candidate.amplicon_len} bp<br>1-based span: {candidate.forward_start_1}–{candidate.reverse_end_1}",
                f"Reverse (5'→3'): 5'-{candidate.reverse_seq}-3'<br>Template span (1-based): {candidate.reverse_start_1}–{candidate.reverse_end_1}<br>0-based: {candidate.reverse_start_0}–{candidate.reverse_end_0}<br>Tm: {candidate.reverse_tm}°C | GC: {candidate.reverse_gc}%",
            ],
            hoverinfo="text",
            showlegend=False,
        )
    )

    pad = max(15, int(template_length * 0.04))
    fig.update_xaxes(title_text="Template Coordinate (1-based bp)", range=[1 - pad, template_length + pad])
    fig.update_yaxes(visible=False, range=[-0.05, 1.08])
    return _base_layout(
        fig,
        f"Primer Binding Map — {candidate.candidate_id} (Amplicon = {candidate.amplicon_len} bp)",
        height=330,
    )


def build_alignment_html(template_seq: str, candidate: EvaluatedCandidate) -> str:
    """Render readable color-coded HTML alignment of the selected primer pair on the template."""
    f0, f1 = candidate.forward_start_0, candidate.forward_end_0
    r0, r1 = candidate.reverse_start_0, candidate.reverse_end_0

    ctx_pad = 30
    view_start = max(0, f0 - ctx_pad)
    view_end = min(len(template_seq), r1 + 1 + ctx_pad)

    parts: List[str] = []
    parts.append(
        f"<div style='font-size:0.8rem;color:#475569;margin-bottom:6px;'>"
        f"Showing 1-based template region <b>{view_start + 1}–{view_end}</b> "
        f"(0-based internal indices {view_start}–{view_end - 1}) | "
        f"<span style='background:#0D9488;color:white;padding:1px 6px;border-radius:4px;'>Forward Primer →</span> "
        f"<span style='background:#BBF7D0;color:#0F172A;padding:1px 6px;border-radius:4px;'>Internal Amplicon</span> "
        f"<span style='background:#2563EB;color:white;padding:1px 6px;border-radius:4px;'>← Reverse Binding Site</span>"
        f"</div>"
    )

    left_flank = html.escape(template_seq[view_start:f0])
    fwd_seg = html.escape(template_seq[f0 : f1 + 1])
    mid_seg = html.escape(template_seq[f1 + 1 : r0])
    rev_seg = html.escape(template_seq[r0 : r1 + 1])
    right_flank = html.escape(template_seq[r1 + 1 : view_end])

    seq_html = (
        f"<span style='color:#64748B;'>5'-...{left_flank}</span>"
        f"<span style='background:#0D9488;color:#FFFFFF;font-weight:700;padding:1px 2px;border-radius:3px;'>{fwd_seg}</span>"
        f"<span style='background:#BBF7D0;color:#0F172A;padding:1px 1px;'>{mid_seg}</span>"
        f"<span style='background:#2563EB;color:#FFFFFF;font-weight:700;padding:1px 2px;border-radius:3px;'>{rev_seg}</span>"
        f"<span style='color:#64748B;'>{right_flank}...-3'</span>"
    )
    parts.append(f"<div class='seq-viewer'>{seq_html}</div>")
    return "".join(parts)


def plot_filtering_funnel(summary: FilteringSummary, top_count: int) -> go.Figure:
    stages = [
        "Returned by Primer3",
        "Unique Evaluated (APER)",
        "Accepted Candidates",
        f"Top Recommended (≤ {top_count})",
    ]
    counts = [
        summary.returned_count,
        summary.evaluated_count,
        summary.accepted_count,
        min(top_count, summary.accepted_count),
    ]
    colors = [COLORS["navy"], COLORS["cyan"], COLORS["teal"], COLORS["success"]]
    fig = go.Figure(
        data=[
            go.Bar(
                y=stages[::-1],
                x=counts[::-1],
                orientation="h",
                marker_color=colors[::-1],
                text=[str(v) for v in counts[::-1]],
                textposition="outside",
            )
        ]
    )
    max_c = max(counts) if counts else 10
    fig.update_xaxes(title_text="Candidate Primer Pairs", range=[0, max(10, max_c * 1.22)])
    return _base_layout(
        fig,
        f"APER Filtering Funnel (Requested: {summary.requested_count} | Rejected: {summary.rejected_count})",
        height=350,
    )


def plot_acceptance_rejection_pie(summary: FilteringSummary) -> go.Figure:
    fig = go.Figure(
        data=[
            go.Pie(
                labels=["Accepted", "Rejected"],
                values=[summary.accepted_count, summary.rejected_count],
                hole=0.42,
                marker=dict(colors=[COLORS["success"], COLORS["error"]]),
                textinfo="percent+value",
                textposition="inside",
                insidetextorientation="horizontal",
            )
        ]
    )
    return _base_layout(fig, "Accepted vs Rejected Unique Candidates", height=350)


def plot_rejection_reasons_bar(summary: FilteringSummary) -> go.Figure:
    if not summary.rejection_reason_counts:
        fig = go.Figure()
        fig.add_annotation(
            x=0.5,
            y=0.5,
            text="No rejected candidates — all evaluated candidates satisfied hard constraints.",
            showarrow=False,
            xref="paper",
            yref="paper",
        )
        return _base_layout(fig, "Rejection Reason Breakdown", height=320)

    items = sorted(summary.rejection_reason_counts.items(), key=lambda kv: kv[1], reverse=True)
    reasons = [k for k, _ in items]
    counts = [v for _, v in items]
    fig = go.Figure(
        data=[
            go.Bar(
                y=reasons[::-1],
                x=counts[::-1],
                orientation="h",
                marker_color=COLORS["error"],
                text=[str(v) for v in counts[::-1]],
                textposition="outside",
            )
        ]
    )
    fig.update_xaxes(title_text="Candidate Failures (multi-label count)")
    return _base_layout(fig, "Rejection Reasons Frequency", height=360)


def plot_top_ranking_bar(top_candidates: List[EvaluatedCandidate], mode: RankingMode) -> go.Figure:
    labels = [f"R{c.rank}: {c.candidate_id}" for c in top_candidates]
    if mode == "primer3":
        values = [c.primer3_pair_penalty for c in top_candidates]
        title = "Top Ranked Pairs — Native Primer3 Penalty (Lower Better)"
        y_title = "Primer3 Pair Penalty"
        color = COLORS["navy"]
    else:
        values = [c.aper_score if c.aper_score is not None else 0.0 for c in top_candidates]
        title = "Top Ranked Pairs — APER Suitability Score (0–100)"
        y_title = "APER Quality Score"
        color = COLORS["teal"]

    max_v = max(values) if values else 1.0
    fig = go.Figure(
        data=[
            go.Bar(
                x=labels,
                y=values,
                marker_color=[COLORS["success"] if i == 0 else color for i in range(len(labels))],
                text=[f"{v:.3f}" if mode == "primer3" else f"{v:.2f}" for v in values],
                textposition="outside",
            )
        ]
    )
    fig.update_yaxes(title_text=y_title, range=[0, max(0.1, max_v * 1.2)])
    return _base_layout(fig, title, height=380)


def plot_multicriteria_radar(top_candidates: List[EvaluatedCandidate]) -> go.Figure:
    short_map = {
        "tm_suitability": "Tm",
        "tm_compatibility": "ΔTm",
        "gc_suitability": "GC%",
        "amplicon_suitability": "Amplicon",
        "hairpin_quality": "Hairpin",
        "homodimer_quality": "Homodimer",
        "heterodimer_quality": "Heterodimer",
    }
    keys = list(CRITERION_LABELS.keys())
    labels = [short_map.get(k, k) for k in keys]
    palette = [COLORS["teal"], COLORS["blue"], COLORS["cyan"], COLORS["warning"], COLORS["navy"]]

    fig = go.Figure()
    for idx, cand in enumerate(top_candidates):
        vals = [cand.criterion_scores.get(k) for k in keys]
        if any(v is None for v in vals):
            continue
        closed_vals = list(vals) + [vals[0]]
        closed_labels = labels + [labels[0]]
        fig.add_trace(
            go.Scatterpolar(
                r=closed_vals,
                theta=closed_labels,
                fill="toself" if idx == 0 else "none",
                name=f"R{cand.rank} ({cand.candidate_id})",
                line=dict(color=palette[idx % len(palette)], width=2.2),
            )
        )
    fig.update_layout(
        polar=dict(radialaxis=dict(visible=True, range=[0, 1.05])),
    )
    fig = _base_layout(fig, "Multi-Criteria Normalized Suitability Radar (0–1)", height=430)
    fig.update_layout(margin=dict(l=64, r=64, t=72, b=82))
    return fig


def plot_quality_contribution_bar(breakdown_rows: List[CriterionBreakdownRow], candidate_id: str) -> go.Figure:
    short_labels = {
        "tm_suitability": "Tm Suitability",
        "tm_compatibility": "ΔTm Compatibility",
        "gc_suitability": "GC Suitability",
        "amplicon_suitability": "Amplicon Size",
        "hairpin_quality": "Hairpin Quality",
        "homodimer_quality": "Homodimer Quality",
        "heterodimer_quality": "Heterodimer Quality",
    }
    labels = [short_labels.get(r.criterion_key, r.criterion_label) for r in breakdown_rows]
    contribs = [r.weighted_contribution if r.weighted_contribution is not None else 0.0 for r in breakdown_rows]
    max_possible = [r.weight_percent for r in breakdown_rows]
    max_x = max(max_possible) if max_possible else 25.0

    fig = go.Figure()
    fig.add_trace(
        go.Bar(
            y=labels[::-1],
            x=max_possible[::-1],
            name="Max Weight (pts)",
            orientation="h",
            marker_color="#E2E8F0",
        )
    )
    fig.add_trace(
        go.Bar(
            y=labels[::-1],
            x=contribs[::-1],
            name="Achieved Score (pts)",
            orientation="h",
            marker_color=COLORS["teal"],
            text=[f"{v:.1f} / {m:.0f}" for v, m in zip(contribs[::-1], max_possible[::-1])],
            textposition="outside",
        )
    )
    fig.update_layout(barmode="overlay")
    fig.update_xaxes(title_text="Score Contribution (pts out of 100)", range=[0, max(25.0, max_x * 1.32)])
    fig = _base_layout(fig, f"APER Criterion Contributions — {candidate_id}", height=400)
    fig.update_layout(margin=dict(l=140, r=55, t=68, b=78))
    return fig


def plot_quality_heatmap(top_candidates: List[EvaluatedCandidate]) -> go.Figure:
    keys = list(CRITERION_LABELS.keys())
    y_labels = [f"Rank {c.rank}: {c.candidate_id}" for c in top_candidates]
    x_labels = [CRITERION_LABELS[k].replace(" Suitability", "").replace(" Thermodynamic Quality", "") for k in keys]

    z_matrix: List[List[Optional[float]]] = []
    text_matrix: List[List[str]] = []
    for cand in top_candidates:
        row_z: List[Optional[float]] = []
        row_t: List[str] = []
        for k in keys:
            val = cand.criterion_scores.get(k)
            row_z.append(val)
            row_t.append(f"{val:.2f}" if val is not None else "N/A")
        z_matrix.append(row_z)
        text_matrix.append(row_t)

    fig = go.Figure(
        data=go.Heatmap(
            z=z_matrix,
            x=x_labels,
            y=y_labels,
            text=text_matrix,
            texttemplate="%{text}",
            colorscale=[[0.0, "#FEE2E2"], [0.5, "#FEF3C7"], [1.0, "#0D9488"]],
            zmin=0.0,
            zmax=1.0,
            colorbar=dict(title="Suitability (0–1)"),
        )
    )
    return _base_layout(fig, "Criterion-Level Normalized Quality Heatmap", height=360)


def plot_tm_comparison(candidates: List[EvaluatedCandidate]) -> go.Figure:
    ids = [f"{c.candidate_id}" + (f" (R{c.rank})" if c.rank else "") for c in candidates]
    fig = go.Figure()
    fig.add_trace(go.Bar(name="Forward Tm (°C)", x=ids, y=[c.forward_tm for c in candidates], marker_color=COLORS["teal"]))
    fig.add_trace(go.Bar(name="Reverse Tm (°C)", x=ids, y=[c.reverse_tm for c in candidates], marker_color=COLORS["blue"]))
    fig.update_layout(barmode="group")
    fig.update_yaxes(title_text="Melting Temperature (°C)")
    return _base_layout(fig, "Forward vs Reverse Melting Temperature Comparison", height=360)


def plot_gc_comparison(candidates: List[EvaluatedCandidate]) -> go.Figure:
    ids = [f"{c.candidate_id}" + (f" (R{c.rank})" if c.rank else "") for c in candidates]
    fig = go.Figure()
    fig.add_trace(go.Bar(name="Forward GC%", x=ids, y=[c.forward_gc for c in candidates], marker_color=COLORS["cyan"]))
    fig.add_trace(go.Bar(name="Reverse GC%", x=ids, y=[c.reverse_gc for c in candidates], marker_color=COLORS["navy"]))
    fig.update_layout(barmode="group")
    fig.update_yaxes(title_text="GC Content (%)", range=[0, 100])
    return _base_layout(fig, "Forward vs Reverse GC Content Comparison", height=360)


def plot_amplicon_lengths(candidates: List[EvaluatedCandidate]) -> go.Figure:
    ids = [f"{c.candidate_id}" + (f" (R{c.rank})" if c.rank else "") for c in candidates]
    lens = [c.amplicon_len for c in candidates]
    fig = go.Figure(
        data=[go.Bar(x=ids, y=lens, marker_color=COLORS["success"], text=[f"{v} bp" for v in lens], textposition="outside")]
    )
    fig.update_yaxes(title_text="Amplicon Size (bp)")
    return _base_layout(fig, "Amplicon Lengths Across Candidate Pairs", height=340)


def plot_penalties_and_aper(candidates: List[EvaluatedCandidate]) -> go.Figure:
    ids = [f"{c.candidate_id}" + (f" (R{c.rank})" if c.rank else "") for c in candidates]
    penalties = [c.primer3_pair_penalty for c in candidates]
    aper_scores = [c.aper_score for c in candidates]

    fig = go.Figure()
    fig.add_trace(go.Bar(name="Primer3 Pair Penalty", x=ids, y=penalties, marker_color=COLORS["navy"], yaxis="y"))
    fig.add_trace(
        go.Scatter(
            name="APER Score (0–100)",
            x=ids,
            y=aper_scores,
            mode="lines+markers",
            marker=dict(color=COLORS["teal"], size=9),
            line=dict(color=COLORS["teal"], width=2.5),
            yaxis="y2",
        )
    )
    fig.update_layout(
        yaxis=dict(title="Primer3 Penalty"),
        yaxis2=dict(title="APER Score (0–100)", overlaying="y", side="right", range=[0, 110]),
    )
    fig = _base_layout(fig, "Primer3 Penalty vs APER Quality Score", height=390)
    fig.update_layout(margin=dict(l=55, r=60, t=68, b=76))
    return fig


def plot_thermo_structures_comparison(candidates: List[EvaluatedCandidate], kind: str) -> go.Figure:
    """Compare Hairpin, Homodimer, or Heterodimer Tm across candidates."""
    ids = [f"{c.candidate_id}" + (f" (R{c.rank})" if c.rank else "") for c in candidates]
    fig = go.Figure()
    if kind == "hairpin":
        fig.add_trace(
            go.Bar(
                name="Forward Hairpin Tm (°C)",
                x=ids,
                y=[c.forward_hairpin.tm_c if c.forward_hairpin.structure_found else 0.0 for c in candidates],
                marker_color=COLORS["teal"],
            )
        )
        fig.add_trace(
            go.Bar(
                name="Reverse Hairpin Tm (°C)",
                x=ids,
                y=[c.reverse_hairpin.tm_c if c.reverse_hairpin.structure_found else 0.0 for c in candidates],
                marker_color=COLORS["cyan"],
            )
        )
        title = "Hairpin Structure Tm (°C; 0 = No Structure)"
    elif kind == "homodimer":
        fig.add_trace(
            go.Bar(
                name="Forward Homodimer Tm (°C)",
                x=ids,
                y=[c.forward_homodimer.tm_c if c.forward_homodimer.structure_found else 0.0 for c in candidates],
                marker_color=COLORS["blue"],
            )
        )
        fig.add_trace(
            go.Bar(
                name="Reverse Homodimer Tm (°C)",
                x=ids,
                y=[c.reverse_homodimer.tm_c if c.reverse_homodimer.structure_found else 0.0 for c in candidates],
                marker_color=COLORS["navy"],
            )
        )
        title = "Homodimer Structure Tm (°C; 0 = No Structure)"
    else:
        fig.add_trace(
            go.Bar(
                name="Heterodimer Tm (°C)",
                x=ids,
                y=[c.heterodimer.tm_c if c.heterodimer.structure_found else 0.0 for c in candidates],
                marker_color=COLORS["warning"],
            )
        )
        title = "Heterodimer Structure Tm (°C; 0 = No Structure)"

    fig.update_layout(barmode="group")
    fig.update_yaxes(title_text="Structure Tm (°C)")
    return _base_layout(fig, title, height=370)
