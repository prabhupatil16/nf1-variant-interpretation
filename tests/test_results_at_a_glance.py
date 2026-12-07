"""The one-page summary copies figures from the analyses' own files and never fails on a missing one."""
import json

from nf1study import results_at_a_glance as g


def test_page_is_built_from_the_summaries():
    text = g.build(now="2026-12-06")
    for heading in ("## Where the scoring stands", "## Splicing", "## Protein", "## False alarms", "## Patients"):
        assert heading in text
    stage2 = g._json(g.SCORED / "stage2_summary.json")
    if stage2:                                   # the first-set figure on the page is the one in the summary file
        a = stage2["splicing_holdout"]["all"]
        assert f"caught {a['sensitivity']['k']} of {a['sensitivity']['n']}" in text


def test_missing_files_are_reported_not_fatal(tmp_path, monkeypatch):
    monkeypatch.setattr(g, "SCORED", tmp_path)
    monkeypatch.setattr(g, "PANEL", tmp_path)
    text = g.build(now="2026-12-06")
    assert text.lower().count("not run yet") >= 3 and "Variant entries with a class: 0." in text


def test_rate_wording():
    assert g._rate({"k": 12, "n": 14, "ci95": [0.572, 0.982]}) == "12 of 14 (86%, 57 to 98)"
    assert g._rate(None) == "not run yet"
    assert json.dumps(g._pct(3, 12)) == '"3 of 12 (25%)"'
