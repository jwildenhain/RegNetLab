"""
Record a captioned video tour of the RegNetLab studio (earlier IoRN / GRN-Sim): all six tabs, a 50-gene simulation, the algorithms and the results.

    python scripts/record_studio_tour.py --url http://localhost:8098 --out-dir docs/tour [--pace 1.0] [--genes 50]

Needs Playwright with Chromium (``pip install playwright && playwright install chromium``) and, for the .mp4, ``ffmpeg``. Point it at a scratch studio, not at the
archive you care about: the tour simulates networks and queues jobs (it adds runs to the archive). Playwright records a .webm of the browser; the script converts it to
.mp4 (H.264) when ffmpeg is installed. Captions are drawn into the page, so the video explains itself without sound. ``--pace 0.4`` shortens the pauses for a dry run.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

CAPTION_JS = """t => {
  let d = document.getElementById('tour-caption');
  if (!d) {
    d = document.createElement('div'); d.id = 'tour-caption';
    d.style.cssText = 'position:fixed;left:50%;bottom:16px;transform:translateX(-50%);max-width:80%;background:rgba(15,23,42,.93);color:#f8fafc;padding:12px 22px;border-radius:12px;' +
      'font:600 17px/1.4 system-ui,sans-serif;z-index:99999;box-shadow:0 6px 26px rgba(0,0,0,.45);text-align:center;pointer-events:none;border:1px solid #6366f1';
    document.body.appendChild(d);
  }
  d.textContent = t; d.style.display = t ? 'block' : 'none';
}"""
SET_SLIDER_JS = """([id, lbl, val]) => {
  const el = document.getElementById(id); el.value = String(val); el.dispatchEvent(new Event('input', {bubbles: true}));
  const l = document.getElementById(lbl); if (l) l.textContent = String(val);
}"""


class Tour:
    def __init__(self, page: Any, pace: float) -> None:
        self.page, self.pace = page, pace

    def say(self, text: str, seconds: float = 4.0) -> None:
        self.page.evaluate(CAPTION_JS, text)
        self.page.wait_for_timeout(int(seconds * 1000 * self.pace))

    def quiet(self) -> None:
        self.page.evaluate(CAPTION_JS, "")

    def wait_idle_button(self, timeout: int = 600000) -> None:
        self.page.wait_for_function("() => { const b = document.getElementById('btn-run-all'); return b && !b.disabled; }", timeout=timeout)

    def scroll_to(self, selector: str, seconds: float = 1.2) -> None:
        self.page.evaluate("s => { const e = document.querySelector(s); if (e) e.scrollIntoView({behavior: 'smooth', block: 'start'}); }", selector)
        self.page.wait_for_timeout(int(seconds * 1000 * self.pace) + 300)

    def tab(self, name: str) -> None:
        self.page.click(f"button[data-tab='{name}']")
        self.page.wait_for_timeout(int(900 * self.pace))


def run(a: argparse.Namespace) -> Path:
    from playwright.sync_api import sync_playwright
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "_video_tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        ctx = browser.new_context(viewport={"width": 1440, "height": 900}, record_video_dir=str(tmp), record_video_size={"width": 1440, "height": 900})
        page = ctx.new_page()
        page.set_default_timeout(120000)
        t = Tour(page, a.pace)
        page.goto(a.url, wait_until="networkidle")
        page.wait_for_selector("#btn-run-all", timeout=60000)
        if page.evaluate("document.documentElement.getAttribute('data-theme')") != "light":
            page.click("#theme-toggle-btn")
        page.wait_for_timeout(800)

        t.say("RegNetLab: simulate, infer, score. Simulate a gene regulatory network, perturb its genes, and see which reverse-engineering algorithms can recover it. Six tabs, left to right.", 6)

        # ---- Tab 1
        t.say("Tab 1 - Simulation & Inference Studio. Six steps: mode, topology and noise, the network, perturbation time-courses, algorithms, and the scored result.", 5)
        for n, cap in ((1, "Step 1: choose the data source - an in silico ODE network, or real data (E. coli SOS, Norman 2019, DREAM4, Replogle p53)."),
                       (2, "Step 2: topology, kinetics engine, number of genes, regulators per gene, noise and seed.")):
            page.click(f"#wstep-{n}")
            t.say(cap, 4.5)
        page.select_option("#sim-mode", "insilico")
        page.wait_for_timeout(500)
        t.wait_idle_button()
        page.select_option("#sim-topology", "modular")
        page.select_option("#sim-kinetics-engine", "hill_nonlinear")
        for args in (("sim-num-genes", "lbl-num-genes", a.genes), ("sim-kav", "lbl-kav", 1.8), ("sim-noise", "lbl-noise", 0.05)):
            page.evaluate(SET_SLIDER_JS, list(args))
        page.fill("#sim-seed", "7")
        t.say(f"A modular network of {a.genes} genes with Hill kinetics, 5% measurement noise, seed 7. The same seed always gives the same network.", 5)
        page.click("#btn-simulate-only")
        t.say("Simulating: every gene is knocked down in turn and the network relaxes to a new steady state (ODE solved per perturbation).", 4)
        t.wait_idle_button()
        page.click("#wstep-3")
        t.scroll_to("#panel-step3-gt")
        t.say("Step 3: the ground-truth network - green arrows activate, red bars inhibit. Click any gene or edge to inspect its kinetics.", 6)
        page.click("#wstep-4")
        t.scroll_to("#panel-step4-pert")
        t.say("Step 4: what the experimenter sees - the response of every gene to every perturbation (matrix X) and the time-courses behind it.", 6)
        page.click("#wstep-5")
        t.scroll_to("#step-section-5")
        t.say("Step 5: pick the reverse-engineering algorithms - 25 are registered, from classic stepwise regression (S2G, G2S, NIR) to CellBox and inspre.", 6)
        page.click("#btn-infer-only")
        t.say("Running the selected algorithms on the perturbation data...", 3)
        t.wait_idle_button()
        page.click("#wstep-6")
        t.scroll_to("#panel-step6-inf")
        t.say("Step 6: each inferred edge is classified against the truth (true positive, false positive, missed, wrong sign) - the 9-state graph - with precision, recall, F1 and AUPR per algorithm.", 8)
        page.click("#theme-toggle-btn")
        t.say("Light and dark theme from the button in the header.", 2.5)
        page.click("#theme-toggle-btn")
        t.scroll_to("#wizard-step-banner", 0.8)

        # ---- Tab 2
        t.tab("tab-sos")
        t.say("Tab 2 - Real-World Benchmarks: published perturbation datasets (E. coli SOS pathway, Norman 2019, DREAM4, Replogle p53) with known interactions, scored the same way.", 7)
        page.click("#btn-load-wrangled")
        t.say("Load the measured data directly and run every algorithm on it.", 4)
        page.wait_for_timeout(int(6000 * a.pace))
        t.tab("tab-sos")
        t.scroll_to("#tbl-sos-benchmark", 1.0)
        t.say("The leaderboard of the loaded dataset: how many of the known interactions each algorithm finds.", 5)

        # ---- Tab 3
        t.tab("tab-history")
        t.say("Tab 3 - Previous Simulations Archive: every network and result is stored in a SQLite archive. Browse the best runs per topology or dynamics, search by run id, click a row to reload it.", 8)
        rows = page.locator("#tbl-history tbody tr")
        if rows.count():
            first = rows.first
            first.scroll_into_view_if_needed()
            first.click(timeout=15000)
            page.wait_for_timeout(int(2500 * a.pace))
            t.scroll_to("#history-detail-panel", 1.0)
            t.say("Opening a run shows its network, perturbation matrix, and the scores of each algorithm.", 5)

        # ---- Tab 4
        t.tab("tab-vcc")
        t.say("Tab 4 - Virtual Cell Challenge: the same network drawn from statistical models (linear SEM, nonlinear SCM, negative-binomial counts, Boolean) turned into a pooled single-cell CRISPR screen.", 8)
        page.select_option("#vcs-new-generator", "linear_sem")
        page.fill("#vcs-new-genes", "30")
        t.scroll_to("#vcs-new-generator", 1.0)
        t.say("Simulate a new screen: a linear structural-equation model on a 30-gene modular graph, CRISPRi knockdown of every gene, 40 cells each. 'All five on the same graph' compares the generators (1-3 minutes).", 7)
        page.click("#btn-vcs-new")
        t.say("Simulating the pooled single-cell screen and fitting all 25 algorithms on it...", 3)
        page.wait_for_selector("#tbl-vcs-new", timeout=400000)
        t.scroll_to("#vcs-new-result", 1.0)
        t.say("Result: AUPR per algorithm against the true graph; grey cells are not clearly above a random ranking. The Virtual Cell Challenge 2026 scores follow below.", 8)
        t.scroll_to("#vcs-panel", 1.0)
        t.say("The stored benchmark below compares algorithms over 1,000 simulated screens, by data generator, noise, graph and perturbation.", 6)

        # ---- Tab 5
        t.tab("tab-figures")
        t.say("Tab 5 - Overall Statistics: a systematic sweep over network size, topology, density and noise, and a leaderboard of all algorithms. A second view shows the thesis and 2006 paper figures.", 8)
        page.click("#btn-tab5-view-historical")
        page.wait_for_timeout(int(2000 * a.pace))
        page.click("#btn-tab5-view-overall")

        # ---- Tab 6
        t.tab("tab-wizard")
        t.say("Long runs go to the queue: set up a network in tab 1 and press 'Queue: Generate + Infer'.", 4)
        page.click("#btn-queue-full")
        page.wait_for_timeout(int(1500 * a.pace))
        t.tab("tab-jobs")
        t.say("Tab 6 - Job Queue: jobs run one at a time in the background, with progress, a log and cancel; finished jobs link to their runs in the archive.", 8)
        t.quiet()
        page.wait_for_timeout(int(1500 * a.pace))
        t.say("That is the studio: simulate, perturb, infer, score - and compare against real data. Source and docs: docs/STUDIO_GUIDE.md", 5)
        t.quiet()
        ctx.close()
        browser.close()
    vids = sorted(tmp.glob("*.webm"))
    if not vids:
        sys.exit("no video was recorded")
    stamp = time.strftime("%Y%m%d")
    webm = out / f"regnetlab_studio_tour_{stamp}.webm"
    shutil.move(str(vids[-1]), webm)
    shutil.rmtree(tmp, ignore_errors=True)
    if shutil.which("ffmpeg"):
        mp4 = webm.with_suffix(".mp4")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(webm), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "24", "-movflags", "+faststart", str(mp4)], check=True)
        return mp4
    return webm


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--url", required=True)
    ap.add_argument("--out-dir", default="docs/tour")
    ap.add_argument("--pace", type=float, default=1.0)
    ap.add_argument("--genes", type=int, default=50)
    a = ap.parse_args()
    print("wrote", run(a))


if __name__ == "__main__":
    main()
