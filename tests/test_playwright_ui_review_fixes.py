"""Regression checks for the defects the UI review of 2026-12-06 found in the studio page (docs/qualification/README.md, "UI review"). Live browser tests:

    GRN_SIM_URL=http://localhost:8098 pytest -m live_server tests/test_playwright_ui_review_fixes.py

Use a scratch studio: the tests run one 12-gene simulation (a row in the archive).
"""
import pytest
from playwright.sync_api import sync_playwright

from _live import APP_URL as BASE_URL

pytestmark = pytest.mark.live_server


@pytest.fixture(scope="module")
def page():
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        pg = browser.new_context(viewport={"width": 1500, "height": 1000}).new_page()
        pg.set_default_timeout(120000)
        pg.goto(BASE_URL, wait_until="networkidle")
        pg.wait_for_selector("#btn-run-all")
        yield pg
        browser.close()


def _wait_enabled(page, selector):
    page.wait_for_timeout(1200)
    page.wait_for_function("s => { const b = document.querySelector(s); return b && !b.disabled; }", arg=selector, timeout=600000)
    page.wait_for_load_state("networkidle")


def test_the_page_calls_itself_regnetlab(page):
    assert page.title().startswith("RegNetLab")
    assert page.inner_text(".brand-badge").strip() == "RegNetLab"


def test_step5_heading_is_one_sentence_and_every_button_is_inside_its_panel(page):
    page.click("#wstep-5")
    label = page.locator("#step-section-5 label.form-label")
    assert label.inner_text().strip().startswith("Step 5: Reverse-Engineering (") and label.inner_text().strip().endswith("Algorithms)")
    assert label.locator(":scope > span").count() == 1, "the sentence must be one flex item, not three"
    assert label.bounding_box()["height"] < 30, "the heading wrapped onto several lines"
    panel = page.locator("#step-section-5").bounding_box()
    for name in ("All (", "Clear", "Thesis Core"):
        box = page.locator("#step-section-5 .btn", has_text=name).first.bounding_box()
        assert box["x"] >= panel["x"] and box["x"] + box["width"] <= panel["x"] + panel["width"] + 1, f"{name!r} sticks out of the Step 5 panel"


def test_step6_is_emptied_when_a_new_network_replaces_the_inferred_one(page):
    page.evaluate("""() => { const el = document.getElementById('sim-num-genes'); el.value = '12'; el.dispatchEvent(new Event('input', {bubbles: true})); el.dispatchEvent(new Event('change', {bubbles: true})); }""")
    page.click("#btn-run-all")
    _wait_enabled(page, "#btn-run-all")
    assert page.locator("#tbl-alg-comparison tbody tr").count() >= 20
    page.click("#btn-simulate-only")
    _wait_enabled(page, "#btn-simulate-only")
    assert page.locator("#tbl-alg-comparison tbody tr").count() == 0, "the previous network's results are still listed beside the new network"
    assert page.inner_text("#st-power").strip() == "--"
    assert page.inner_text("#active-alg-badge").strip() == "not run"
    assert "No algorithm has been run" in page.inner_text("#statmat-subtitle")


def test_a_mode_switch_never_says_zero_edges_for_a_network_that_has_edges(page):
    page.click("#wstep-1")
    page.click("#btn-run-all")
    _wait_enabled(page, "#btn-run-all")
    edges = page.inner_text("#gt-summary-badge")
    assert " 0 Edges" not in edges and "Edges" in edges
    page.select_option("#sim-mode", "insilico")           # runs the pipeline again; the badge must not pass through "0 Edges"
    assert " 0 Edges" not in page.inner_text("#gt-summary-badge")
    _wait_enabled(page, "#btn-run-all")


def test_the_archive_actions_stay_in_view_beside_the_wide_table(page):
    page.click("button[data-tab='tab-history']")
    page.select_option("#archive-filter-type", "everything")
    page.wait_for_selector("#tbl-history tbody tr")
    box = page.get_by_role("button", name="Open in Studio").first.bounding_box()
    assert box is not None and box["x"] + box["width"] <= 1500, "the action buttons are scrolled out of sight to the right of the table"
    # the row of buttons is one table cell, not a flex box that breaks the row's borders
    assert page.evaluate("document.querySelector('#tbl-history tbody tr td:last-child').style.display") == ""


def test_run_downloads_are_never_empty_files(page):
    page.click("button[data-tab='tab-history']")
    run_id = page.evaluate("document.querySelector('#tbl-history tbody tr code').textContent.trim()")
    for fmt in ("msmt", "pert"):
        r = page.request.get(f"{BASE_URL}/api/download?format={fmt}&run_id={run_id}")
        assert r.status == 200 and len(r.body()) > 10, f".{fmt} of {run_id} is empty"


def test_the_leaderboard_shows_all_columns_and_each_standing_label_belongs_to_its_row(page):
    page.click("button[data-tab='tab-figures']")
    page.wait_for_selector("#tbl-overall-leaderboard tbody tr")
    wrapper = page.evaluate("(() => { const w = document.getElementById('tbl-overall-leaderboard').parentElement; return [w.scrollWidth, w.clientWidth]; })()")
    assert wrapper[0] <= wrapper[1] + 1, "the table is wider than its panel: the standing column is scrolled out of sight"
    leaderboard = page.request.get(f"{BASE_URL}/api/benchmark/overall_stats").json()["algorithm_leaderboard"]
    rows = page.locator("#tbl-overall-leaderboard tbody tr")
    assert rows.count() == len(leaderboard)
    for i, entry in enumerate(leaderboard):
        label = rows.nth(i).locator("td:last-child").inner_text().strip()
        assert label == f"#{i + 1} {entry['standing_badge']}", f"row {i + 1} ({entry['algorithm_key']}) says {label!r}"


def _ensure_a_run(page):
    page.click("button[data-tab='tab-wizard']")
    if not page.evaluate("!!(APP_STATE.inferred && APP_STATE.inferred.aic_profile)"):
        page.click("#btn-run-all")
        _wait_enabled(page, "#btn-run-all")


def test_the_aic_profile_is_drawn_across_the_whole_plot_although_its_values_are_negative(page):
    _ensure_a_run(page)
    aic = page.evaluate("APP_STATE.inferred.aic_profile")
    assert min(aic["s2g_aic"]) < 0, "the case under test: a good fit has an AIC cost below zero"
    drawn = page.evaluate("""() => {
      const c = document.getElementById('canvas-aic-curve'), d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
      const near = (i, r, g, b) => Math.abs(d[i] - r) < 45 && Math.abs(d[i + 1] - g) < 45 && Math.abs(d[i + 2] - b) < 45;
      let columns = 0;
      for (let x = 40; x < c.width - 14; x++) {
        for (let y = 24; y < c.height - 22; y++) { const i = 4 * (y * c.width + x); if (near(i, 2, 132, 199) || near(i, 16, 185, 129)) { columns++; break; } }
      }
      return [columns, c.width - 54];
    }""")
    assert drawn[0] >= 0.9 * drawn[1], f"the curve covers {drawn[0]} of {drawn[1]} columns: the negative part is outside the plot"


def test_the_step6_comparison_table_fits_its_panel(page):
    _ensure_a_run(page)
    page.click("#wstep-6")
    page.wait_for_selector("#tbl-alg-comparison tbody tr")
    wrapper = page.evaluate("(() => { const w = document.getElementById('tbl-alg-comparison').parentElement; return [w.scrollWidth, w.clientWidth]; })()")
    assert wrapper[0] <= wrapper[1] + 1, "F1 and Total Errors are scrolled out of the panel"
