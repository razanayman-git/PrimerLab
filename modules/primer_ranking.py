"""APER Primer Ranking module supporting Native Primer3 and Custom APER Weighted modes."""

from typing import List, Literal, Tuple

from modules.primer_evaluation import EvaluatedCandidate

RankingMode = Literal["primer3", "aper_weighted"]


def rank_accepted_candidates(
    candidates: List[EvaluatedCandidate],
    mode: RankingMode = "primer3",
    top_n: int = 5,
) -> Tuple[List[EvaluatedCandidate], List[EvaluatedCandidate]]:
    """Rank ONLY accepted primer pairs deterministically and select up to top_n pairs.

    - Mode 'primer3': sorts by Primer3 pair penalty ascending, then candidate_id ascending.
    - Mode 'aper_weighted': sorts by APER quality score descending, using Primer3 pair penalty
      ascending as secondary tie-breaker, then candidate_id ascending. Candidates with
      unavailable APER scores are placed after scored accepted candidates.

    Returns (all_ranked_accepted, top_n_recommended).
    """
    # Clear any previous ranks across all candidates first
    for cand in candidates:
        cand.rank = None

    accepted = [c for c in candidates if c.status == "Accepted"]
    if not accepted:
        return [], []

    if mode == "aper_weighted":
        def sort_key(c: EvaluatedCandidate):
            has_score = 0 if c.aper_score is not None else 1
            score_neg = -float(c.aper_score) if c.aper_score is not None else 0.0
            return (
                has_score,
                score_neg,
                float(c.primer3_pair_penalty),
                abs(c.delta_tm) if c.delta_tm is not None else 999.0,
                c.candidate_id,
            )
    else:
        def sort_key(c: EvaluatedCandidate):
            aper_neg = -float(c.aper_score) if c.aper_score is not None else 0.0
            return (
                float(c.primer3_pair_penalty),
                aper_neg,
                c.candidate_id,
            )

    ranked = sorted(accepted, key=sort_key)
    for idx, cand in enumerate(ranked, start=1):
        cand.rank = idx

    top_selected = ranked[: max(1, int(top_n))]
    return ranked, top_selected
