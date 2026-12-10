"""End-to-end Streamlit AppTest UI verification across all 10 navigation pages and buttons."""

from pathlib import Path

from streamlit.testing.v1 import AppTest

ALL_PAGES = [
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


def test_app_startup_and_try_example_flow():
    app_path = str(Path(__file__).resolve().parent.parent / "app.py")
    at = AppTest.from_file(app_path, default_timeout=45)
    at.run()
    assert not at.exception

    # Click "Try Example Sequence" on Home page
    try_btn = [b for b in at.button if "Try Example Sequence" in b.label][0]
    try_btn.click().run()
    assert not at.exception
    assert at.session_state["nav_page"] == "Primer Designer"
    assert at.session_state["pipeline_executed"] is True
    assert len(at.session_state["top_candidates"]) == 5

    # Visit all 10 navigation pages with active results
    for page in ALL_PAGES:
        at.sidebar.radio[0].set_value(page).run()
        assert not at.exception, f"Exception on page {page}: {at.exception}"

    # Test switching ranking mode on Primer Ranking and Recommendation page
    at.sidebar.radio[0].set_value("Primer Ranking and Recommendation").run()
    assert not at.exception
    mode_radio = [r for r in at.radio if "Select Ranking Method" in r.label][0]
    mode_radio.set_value("aper_weighted").run()
    recalc_btn = [b for b in at.button if "Recalculate Ranking" in b.label][0]
    recalc_btn.click().run()
    assert not at.exception
    assert at.session_state["ranking_mode"] == "aper_weighted"
    top_aper = at.session_state["top_candidates"]
    assert top_aper[0].aper_score >= top_aper[1].aper_score
    assert top_aper[0].candidate_id == "CAND-073"

    # Test Reset Default Weights
    reset_w_btn = [b for b in at.button if "Reset Default Weights" in b.label][0]
    reset_w_btn.click().run()
    assert not at.exception

    # Test Clear Input on Primer Designer
    at.sidebar.radio[0].set_value("Primer Designer").run()
    clear_btn = [b for b in at.button if "Clear Input" in b.label][0]
    clear_btn.click().run()
    assert not at.exception
    assert at.session_state["pipeline_executed"] is False
    assert at.session_state["active_sequence"] is None
