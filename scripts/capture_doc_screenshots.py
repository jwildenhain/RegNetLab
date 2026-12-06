"""
Take the screenshots of the studio that the README and the wiki show: every tab in the light and in the dark theme, after one real run, each waited until the page is idle.

    python scripts/capture_doc_screenshots.py --url http://localhost:8098 --out docs/screenshots/studio [--genes 16]

Use a SCRATCH studio (it simulates one network, which adds a run to the archive). The file names say what is on the picture, nothing is reused under a second name;
`docs/screenshots/` holds earlier pictures from before the rename that are not replaced by these.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

TABS = [
    ("tab-wizard", "tab1_studio", "Tab 1: simulation and inference studio, after one run"),
    ("tab-sos", "tab2_real_world_benchmarks", "Tab 2: real-world benchmarks"),
    ("tab-history", "tab3_archive", "Tab 3: previous simulations archive"),
    ("tab-vcc", "tab4_virtual_cell_challenge", "Tab 4: Virtual Cell Challenge"),
    ("tab-figures", "tab5_overall_statistics", "Tab 5: overall statistics"),
    ("tab-jobs", "tab6_job_queue", "Tab 6: job queue"),
]


def idle(page: Any, timeout: int = 900000) -> None:
    page.wait_for_function("() => { const g = document.getElementById('global-load'); return !g || g.getAttribute('aria-busy') !== 'true'; }", timeout=timeout)
    page.wait_for_function("() => { const b = document.getElementById('btn-run-vcc'); return !b || !b.disabled; }", timeout=timeout)
    page.wait_for_load_state("networkidle", timeout=timeout)
    page.wait_for_timeout(800)          # colour transitions (about 300 ms) and canvas redraws


def set_theme(page: Any, theme: str) -> None:
    if page.evaluate("document.documentElement.getAttribute('data-theme')") != theme:
        page.click("#theme-toggle-btn")
        page.wait_for_timeout(900)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--url", default="http://localhost:8098")
    ap.add_argument("--out", required=True)
    ap.add_argument("--genes", type=int, default=16)
    ap.add_argument("--width", type=int, default=1500)
    ap.add_argument("--height", type=int, default=1000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    from playwright.sync_api import sync_playwright
    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        page = browser.new_context(viewport={"width": a.width, "height": a.height}).new_page()
        page.set_default_timeout(60000)
        page.goto(a.url, wait_until="networkidle")
        page.wait_for_selector("#btn-run-all")
        idle(page)
        # one real run: a network of --genes genes, every algorithm ticked, seed 7
        page.evaluate("""(n) => { const el = document.getElementById('sim-num-genes'); el.value = String(n); el.dispatchEvent(new Event('input', {bubbles: true})); el.dispatchEvent(new Event('change', {bubbles: true})); }""", a.genes)
        page.click("#btn-run-all")
        page.wait_for_timeout(1500)
        page.wait_for_function("() => { const b = document.getElementById('btn-run-all'); return b && !b.disabled; }", timeout=900000)
        idle(page)
        taken = []
        for theme in ("light", "dark"):
            set_theme(page, theme)
            for tab, stem, caption in TABS:
                page.click(f"button[data-tab='{tab}']")
                idle(page)
                if tab == "tab-history":     # the archive with a run opened below the table, as a reader would see it
                    page.get_by_role("button", name="View Details").first.click()
                    idle(page)
                    page.evaluate("document.getElementById('tbl-history').scrollIntoView({block: 'start'}); window.scrollBy(0, -140)")      # the sticky header covers the top 125 px
                    page.wait_for_timeout(500)
                else:                        # a tab opens where the last one was left: start every picture at the top of the page
                    page.evaluate("window.scrollTo(0, 0)")
                    page.wait_for_timeout(400)
                path = out / f"{stem}_{theme}.png"
                page.screenshot(path=str(path))
                taken.append((path.name, caption, theme))
                print(f"{path.name:44} {caption} ({theme})", flush=True)
            page.click("button[data-tab='tab-wizard']")
            idle(page)
            page.evaluate("window.scrollTo(0, 0)")
            # a full-page picture is stitched from the scrolled page: the sticky header would be drawn in the middle of it
            handle = page.add_style_tag(content=".topbar { position: static !important; }")
            page.screenshot(path=str(out / f"tab1_studio_full_page_{theme}.png"), full_page=True)
            handle.evaluate("el => el.remove()")
            print(f"tab1_studio_full_page_{theme}.png", flush=True)
        browser.close()


if __name__ == "__main__":
    main()
