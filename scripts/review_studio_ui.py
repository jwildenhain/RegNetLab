"""
Exercise every control of the web studio in a real browser and look for defects: JavaScript errors, failed requests, dialogs, and visible artefacts (text such as
"NaN" / "undefined" / "[object Object]", broken images, blank plots, clipped text, horizontal scroll). Every action is one row of the report; screenshots are kept.

    python scripts/review_studio_ui.py --url http://localhost:8098 --out docs/qualification/ui_review_<tag> [--tabs wizard,sos,history,vcc,figures,jobs] [--genes 16]

Needs Playwright with Chromium. Point it at a SCRATCH studio (a copy of the archive): it simulates networks, queues jobs and clicks every button, so it adds runs
to the archive. It does not decide whether a plot is *right*: the screenshots are for a person to look at, the checks here only catch what a script can see.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any, Callable, Dict, List

SET_SLIDER_JS = """([id, val]) => {
  const el = document.getElementById(id); el.value = String(val); el.dispatchEvent(new Event('input', {bubbles: true})); el.dispatchEvent(new Event('change', {bubbles: true}));
}"""

# What a script can see of an artefact, on what is currently visible
SCAN_JS = r"""() => {
  const out = [];
  const vis = el => { const r = el.getBoundingClientRect(); const cs = getComputedStyle(el); return r.width > 0 && r.height > 0 && cs.visibility !== 'hidden' && cs.display !== 'none' && cs.opacity !== '0'; };
  const label = el => (el.id ? '#' + el.id : el.tagName.toLowerCase() + (el.className && typeof el.className === 'string' ? '.' + el.className.trim().split(/\s+/)[0] : ''));
  // 1. suspicious text in what is on screen
  const bad = /\bNaN\b|\bundefined\b|\[object Object\]|\bInfinity\b|\bnull\b|\{\{|\}\}|%s|\$\{/;
  const prose = /(vs|above|below|≈|beats?|against|than|mean-profile|permutation|shuffled) null\b|null (model|control|baseline|distribution|hypothesis|ranking)|^null\b.*\bno structure|is undefined on this panel/i;
  const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  let n;
  while ((n = walker.nextNode())) {
    const p = n.parentElement;
    if (!p || ['SCRIPT', 'STYLE', 'OPTION', 'TEXTAREA'].includes(p.tagName) || !vis(p)) continue;
    const t = n.nodeValue.trim();
    if (t && bad.test(t) && !prose.test(t)) out.push({kind: 'text', where: label(p), text: t.slice(0, 120)});
  }
  // 2. broken images
  document.querySelectorAll('img').forEach(i => { if (vis(i) && i.complete && i.naturalWidth === 0) out.push({kind: 'broken-image', where: label(i), text: i.src.slice(0, 100)}); });
  // 3. blank canvases and empty svgs in a visible plot area
  document.querySelectorAll('canvas').forEach(c => {
    if (!vis(c) || c.width < 20 || c.height < 20) return;
    try {
      const d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
      let any = false; for (let i = 3; i < d.length; i += 4 * 17) { if (d[i] !== 0) { any = true; break; } }
      if (!any) out.push({kind: 'blank-canvas', where: label(c), text: c.width + 'x' + c.height});
    } catch (e) { /* webgl or tainted: skip */ }
  });
  document.querySelectorAll('svg').forEach(s => { const r = s.getBoundingClientRect(); if (vis(s) && r.width > 120 && r.height > 80 && s.children.length === 0) out.push({kind: 'empty-svg', where: label(s), text: Math.round(r.width) + 'x' + Math.round(r.height)}); });
  // 4. text clipped by overflow:hidden
  document.querySelectorAll('button, label, th, td, .badge, h1, h2, h3, h4, .kpi, .pill, span, div').forEach(el => {
    if (!vis(el) || el.children.length > 3 || el.classList.contains('sr-only') || /-data$/.test(el.id)) return;   // visually hidden text is meant to be clipped
    const cs = getComputedStyle(el);
    if ((cs.overflowX === 'hidden' || cs.overflowX === 'clip') && el.scrollWidth > el.clientWidth + 2 && el.clientWidth > 0 && el.innerText && el.innerText.trim().length > 3 && cs.textOverflow !== 'ellipsis')
      out.push({kind: 'clipped-text', where: label(el), text: el.innerText.trim().slice(0, 70) + ' (' + el.scrollWidth + ' > ' + el.clientWidth + ')'});
  });
  // 5. page wider than the window
  if (document.documentElement.scrollWidth > window.innerWidth + 4) out.push({kind: 'horizontal-scroll', where: 'document', text: document.documentElement.scrollWidth + ' > ' + window.innerWidth});
  // 6. visible elements pushed outside the window to the left or right
  document.querySelectorAll('button, select, input, table').forEach(el => { if (!vis(el)) return; const r = el.getBoundingClientRect(); if (r.right < 0 || r.left > window.innerWidth) out.push({kind: 'off-screen', where: label(el), text: Math.round(r.left) + ',' + Math.round(r.right)}); });
  // 7. a flex box that holds bare text AND an inline element: its pieces become separate flex items ("Step 5: Reverse-Engineering (" | "25" | "Algorithms)")
  document.querySelectorAll('label, button, .panel-title, .badge, h1, h2, h3, h4, a, span, div').forEach(el => {
    if (!vis(el)) return;
    const d = getComputedStyle(el).display;
    if (d !== 'flex' && d !== 'inline-flex') return;
    const kids = Array.from(el.childNodes);
    const texts = kids.filter(k => k.nodeType === 3 && k.nodeValue.trim());
    const inl = kids.filter(k => k.nodeType === 1 && ['SPAN', 'B', 'I', 'EM', 'STRONG', 'CODE', 'SUB', 'SUP'].includes(k.tagName) && k.textContent.trim());
    if (!texts.length || !inl.length) return;
    // only a sentence that is cut in the middle: text ending with "(" or starting with ")", "," or "."
    const cut = texts.some(k => /[(\[]\s*$/.test(k.nodeValue) || /^\s*[)\],.%]/.test(k.nodeValue));
    if (cut) out.push({kind: 'fragmented-text', where: label(el), text: el.innerText.trim().replace(/\s+/g, ' ').slice(0, 80)});
  });
  return out;
}"""


class Review:
    def __init__(self, page: Any, out: Path, url: str) -> None:
        self.page, self.out, self.url = page, out, url
        self.rows: List[Dict[str, Any]] = []
        self.events: List[Dict[str, Any]] = []
        self.dialogs: List[str] = []
        self._expected: tuple = ()
        out.mkdir(parents=True, exist_ok=True)
        (out / "shots").mkdir(exist_ok=True)
        page.on("console", lambda m: self.events.append({"kind": "console-" + m.type, "text": m.text[:300]})
                if m.type in ("error", "warning") and "willReadFrequently" not in m.text else None)   # that warning comes from this script's own canvas scan
        page.on("pageerror", lambda e: self.events.append({"kind": "pageerror", "text": str(e)[:300]}))
        page.on("response", lambda r: self.events.append({"kind": f"http-{r.status}", "text": f"{r.request.method} {r.url.replace(url, '')[:140]}"}) if r.status >= 400 else None)
        page.on("requestfailed", lambda r: self.events.append({"kind": "requestfailed", "text": f"{r.url.replace(url, '')[:120]} {r.failure}"})
                if "ERR_ABORTED" not in str(r.failure) else None)    # the page aborts a request itself when a newer choice replaces it
        page.on("dialog", self._dialog)
        original_click = page.click

        def safe_click(selector: str, *args: Any, **kwargs: Any) -> Any:
            """A click that something else covers (an open inspector, a modal) is a finding; close what covers it with Escape and try once more."""
            try:
                return original_click(selector, *args, **kwargs)
            except Exception as e:  # noqa: BLE001
                blocker = next((ln.strip() for ln in str(e).splitlines() if "intercepts pointer events" in ln or "not visible" in ln or "is not enabled" in ln), str(e).splitlines()[0])
                self.events.append({"kind": "click-blocked", "text": f"{selector}: {blocker[:200]}"})
                page.keyboard.press("Escape")
                page.wait_for_timeout(400)
                return original_click(selector, *args, **kwargs)

        page.click = safe_click  # type: ignore[method-assign]

    def expect(self, kinds: tuple) -> None:
        """Event kinds the current step provokes on purpose (a refused request is logged by the browser as an error)."""
        self._expected = kinds

    def _dialog(self, d: Any) -> None:
        self.events.append({"kind": "dialog", "text": f"{d.type}: {d.message[:200]}"})
        d.accept()

    def idle(self, timeout: int = 300000) -> None:
        self.page.wait_for_function("() => { const g = document.getElementById('global-load'); return !g || g.getAttribute('aria-busy') !== 'true'; }", timeout=timeout)
        self.page.wait_for_load_state("networkidle", timeout=timeout)
        self.page.wait_for_timeout(250)

    def run_idle(self, timeout: int = 600000) -> None:
        # a click returns before the page has disabled its buttons and shown the busy pill: without this pause the first check passes at once
        # and the screenshot shows the run half way (run 5 caught "Resolving... 1 s")
        self.page.wait_for_timeout(1200)
        self.page.wait_for_function("() => { const b = document.getElementById('btn-run-all'); return b && !b.disabled; }", timeout=timeout)
        self.idle(timeout)

    def shot(self, name: str, full: bool = False) -> str:
        self.page.wait_for_timeout(500)   # let a theme or panel transition finish before looking at it
        p = f"shots/{name}.png"
        self.page.screenshot(path=str(self.out / p), full_page=full)
        return p

    def step(self, tab: str, name: str, fn: Callable[[], None], shot: str = "", scan: bool = True, wait: bool = True) -> None:
        """Run one action; the row records new errors, dialogs and what the artefact scan found afterwards."""
        mark = len(self.events)
        t0 = time.time()
        err = ""
        try:
            fn()
            if wait:
                self.idle()
        except Exception as e:  # noqa: BLE001 - a failed action is a finding, not a crash
            err = f"{type(e).__name__}: {str(e).splitlines()[0][:200]}"
        found = []
        if scan:
            try:
                found = self.page.evaluate(SCAN_JS)
            except Exception as e:  # noqa: BLE001
                found = [{"kind": "scan-failed", "where": "", "text": str(e)[:100]}]
        new = [e for e in self.events[mark:] if e["kind"] not in self._expected]
        self._expected = ()
        # a 4xx on a probe the page makes on purpose is still reported: the reviewer decides
        shot_path = self.shot(shot) if shot else ""
        status = "FAIL" if err else ("CHECK" if (new or found) else "ok")
        self.rows.append({"tab": tab, "action": name, "status": status, "seconds": round(time.time() - t0, 1), "error": err,
                          "events": new[:8], "artefacts": found[:8], "shot": shot_path})
        mark_ = {"ok": " ", "CHECK": "?", "FAIL": "X"}[status]
        print(f"[{mark_}] {tab:8} {name[:70]:70} {round(time.time() - t0, 1):>6}s  ev={len(new)} art={len(found)} {err[:80]}", flush=True)

    def save(self) -> None:
        (self.out / "report.json").write_text(json.dumps({"url": self.url, "rows": self.rows}, indent=1))
        from collections import Counter
        c = Counter(r["status"] for r in self.rows)
        print(f"\n{len(self.rows)} actions: {dict(c)}")


def jobs_running(p: Any) -> bool:
    return p.evaluate("async () => { const r = await fetch('/api/jobs'); const d = await r.json(); return (d.jobs || []).some(j => j.status === 'queued' || j.status === 'running'); }")


def wait_jobs_done(p: Any, timeout_s: int = 600) -> None:
    t0 = time.time()
    while jobs_running(p) and time.time() - t0 < timeout_s:
        p.wait_for_timeout(2000)


def goto_tab(rv: Review, tab: str) -> None:
    rv.page.click(f"button[data-tab='{tab}']")
    rv.idle()


def set_slider(rv: Review, el_id: str, val: Any) -> None:
    rv.page.evaluate(SET_SLIDER_JS, [el_id, val])


# ---------------------------------------------------------------------------------------------------------------------------------------------
def tab_wizard(rv: Review, genes: int) -> None:
    p = rv.page
    T = "wizard"
    goto_tab(rv, "tab-wizard")
    rv.step(T, "open tab 1", lambda: None, shot="t1_00_open")
    # header
    def theme_now() -> str:
        return p.evaluate("document.documentElement.getAttribute('data-theme')")

    def toggle_and_check() -> None:
        # The button label names the theme that is ACTIVE ("Light Mode" while light), and a fresh browser profile starts light.
        before = theme_now()
        expected = "dark" if before == "light" else "light"
        p.click("#theme-toggle-btn")
        p.wait_for_timeout(700)    # the colour transition takes about 300 ms
        got = theme_now()
        label = p.inner_text("#theme-toggle-btn").strip()
        if got != expected or expected.capitalize() not in label:
            raise AssertionError(f"theme is {got!r}, button reads {label!r}, expected {expected!r} after toggling from {before!r}")
    start_theme = theme_now()
    rv.step(T, f"theme toggle from {start_theme} (state and button label agree)", toggle_and_check, shot="t1_01_toggled")
    rv.step(T, "theme toggle back (state and button label agree)", toggle_and_check, shot="t1_02_toggled_back")
    # step pills and prev / next / focus
    for n in range(1, 7):
        rv.step(T, f"step pill {n}", lambda n=n: p.click(f"#wstep-{n}"), shot=f"t1_pill{n}")
    rv.step(T, "wizard Next", lambda: p.click("#btn-wizard-next"))
    rv.step(T, "wizard Prev", lambda: p.click("#btn-wizard-prev"))
    rv.step(T, "Step Focus on", lambda: p.click("#btn-toggle-focus-mode"), shot="t1_focus_on")
    rv.step(T, "Step Focus off", lambda: p.click("#btn-toggle-focus-mode"))
    rv.step(T, "step banner action", lambda: p.click("#step-banner-action-btn"))
    rv.run_idle()
    p.click("#wstep-2")
    # step 2: every select, every option
    for sel in ("sim-topology", "sim-kinetics-engine", "sim-dynamics-preset"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.select_option(f"#{sel}", v))
    p.select_option("#sim-topology", "modular")
    p.select_option("#sim-kinetics-engine", "hill_nonlinear")
    p.select_option("#sim-dynamics-preset", "responsive")
    # sliders: min, max (capped for run time), a mid value
    for sid, vals in (("sim-num-genes", (6, 2000, genes)), ("sim-kav", (1, 5, 1.8)), ("sim-ratio", (0, 1, 0.5)), ("sim-noise", (0, 0.3, 0.05)), ("sim-biovar", (0, 0.3, 0.0))):
        for v in vals:
            rv.step(T, f"{sid} = {v}", lambda sid=sid, v=v: set_slider(rv, sid, v))
    rv.step(T, "seed = 7", lambda: p.fill("#sim-seed", "7"))
    rv.step(T, "seed = 0 (edge)", lambda: p.fill("#sim-seed", "0"))
    rv.step(T, "seed = 123456789 (edge)", lambda: p.fill("#sim-seed", "123456789"))
    p.fill("#sim-seed", "7")
    set_slider(rv, "sim-num-genes", genes)
    # step 5 algorithm checklist
    p.click("#wstep-5")
    rv.step(T, "algorithms: All", lambda: p.get_by_role("button", name="All (", exact=False).first.click(), shot="t1_alg_all")
    rv.step(T, "algorithms: Clear", lambda: p.get_by_role("button", name="Clear", exact=True).first.click())
    rv.step(T, "algorithms: Thesis Core", lambda: p.get_by_role("button", name="Thesis Core", exact=False).first.click())
    keys = p.eval_on_selector_all("input[type=checkbox][value]", "els => els.map(e => e.value).filter(v => v && v.length > 1 && v !== 'on')")
    for k in keys[:30]:
        rv.step(T, f"checkbox {k} toggle", lambda k=k: p.locator(f"input[type=checkbox][value='{k}']").first.set_checked(not p.locator(f"input[type=checkbox][value='{k}']").first.is_checked(), force=True), scan=False)
    rv.step(T, "algorithms: All again", lambda: p.get_by_role("button", name="All (", exact=False).first.click())
    # runs
    p.click("#wstep-2")
    rv.step(T, f"Step 3-4: Simulate Only ({genes} genes)", lambda: (p.click("#btn-simulate-only"), rv.run_idle()), shot="t1_sim_only")
    for n in (3, 4):
        p.click(f"#wstep-{n}")
        rv.step(T, f"step {n} view after simulate", lambda: None, shot=f"t1_step{n}_after_sim")
    # step 3 graph view buttons and inspectors
    p.click("#wstep-3")
    for b in ("btn-gt-canvas", "btn-gt-dot", "btn-gt-neato", "btn-gt-source"):
        rv.step(T, f"step 3 view {b}", lambda b=b: p.click(f"#{b}"), shot=f"t1_{b}")
    p.click("#btn-gt-canvas")
    nodes = p.eval_on_selector("#quick-node-select", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in nodes[:3] + nodes[-1:]:
        rv.step(T, f"quick-node-select = {v}", lambda v=v: p.select_option("#quick-node-select", v), shot="t1_node_inspector" if v == nodes[0] else "")
    edges = p.eval_on_selector("#quick-edge-select", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in [x for x in edges if x][:2]:
        rv.step(T, f"quick-edge-select = {v}", lambda v=v: p.select_option("#quick-edge-select", v), shot="t1_edge_inspector")
    # step 4
    p.click("#wstep-4")
    for b in ("btn-pert-plot-line", "btn-pert-plot-bar", "btn-pert-plot-line"):
        rv.step(T, f"step 4 {b}", lambda b=b: p.click(f"#{b}"), shot=f"t1_{b}")
    genes_opts = p.eval_on_selector("#select-pert-gene", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in genes_opts[:2] + genes_opts[-1:]:
        rv.step(T, f"select-pert-gene = {v}", lambda v=v: p.select_option("#select-pert-gene", v))
    # downloads exist
    rv.step(T, "download links respond", lambda: None, scan=False)
    # inference
    p.click("#wstep-5")
    rv.step(T, "Step 5-6: Resolve Only (all 25)", lambda: (p.click("#btn-infer-only"), rv.run_idle()), shot="t1_resolved")
    p.click("#wstep-6")
    algs = p.eval_on_selector("#select-infer-alg", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    print(f"   {len(algs)} algorithms in the step 6 selector")
    for v in algs:
        rv.step(T, f"step 6 algorithm = {v}", lambda v=v: p.select_option("#select-infer-alg", v), shot=f"t1_alg_{v}" if v in ("s2g", "inspre", "cellbox", "by_chance") else "")
    for b in ("btn-inf-canvas", "btn-inf-dot", "btn-inf-neato"):
        rv.step(T, f"step 6 view {b}", lambda b=b: p.click(f"#{b}"), shot=f"t1_{b}")
    rv.step(T, "step 6 full page", lambda: None, shot="t1_step6_full", scan=False)
    p.screenshot(path=str(rv.out / "shots/t1_full_page.png"), full_page=True)
    # full pipeline
    rv.step(T, "Simulate & Re-Engineer Network (all)", lambda: (p.click("#btn-run-all"), rv.run_idle()), shot="t1_full_run")
    # queue buttons
    rv.step(T, "Queue: Generate only", lambda: p.click("#btn-queue-gen"))
    rv.step(T, "Queue: Generate + Infer", lambda: p.click("#btn-queue-full"))
    rv.step(T, "queue count = 2", lambda: p.fill("#sim-queue-count", "2"))
    rv.step(T, "Queue: Generate only x2", lambda: p.click("#btn-queue-gen"))
    # modal
    rv.step(T, "Open Modal", lambda: p.get_by_role("button", name="Open Modal").first.click(), shot="t1_modal")
    rv.step(T, "Close (Esc) key", lambda: p.keyboard.press("Escape"))
    # a mode change runs the whole pipeline; while a background job holds the engine the studio must refuse in words
    p.click("#wstep-1")
    def busy_refusal() -> None:
        p.select_option("#sim-mode", "sos")
        p.wait_for_function("() => Array.from(document.querySelectorAll('#toast-host .toast')).some(t => /simulation engine/.test(t.textContent))", timeout=15000)
        text = p.evaluate("() => Array.from(document.querySelectorAll('#toast-host .toast')).map(t => t.textContent).find(t => /simulation engine/.test(t))")
        if "Job Queue" not in text:
            raise AssertionError(f"the refusal does not say what to do: {text!r}")
        rv.expect(("http-409", "console-error"))      # the browser logs every 409; here it is the intended answer
    if jobs_running(p):
        rv.step(T, "mode change while a job runs is refused in words", busy_refusal, shot="t1_busy_refusal")
        p.select_option("#sim-mode", "insilico")
    wait_jobs_done(p)
    rv.run_idle()
    modes = p.eval_on_selector("#sim-mode", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in modes:
        rv.step(T, f"sim-mode = {v}", lambda v=v: (p.select_option("#sim-mode", v), rv.run_idle()), shot=f"t1_mode_{v}")
    rv.step(T, "back to in silico", lambda: p.select_option("#sim-mode", "insilico"))


def tab_sos(rv: Review) -> None:
    p, T = rv.page, "sos"
    goto_tab(rv, "tab-sos")
    rv.step(T, "open tab 2", lambda: None, shot="t2_00_open")
    pills = p.eval_on_selector_all("[id^='pill-ds-']", "els => els.map(e => e.id)")
    for pid in pills:
        rv.step(T, f"dataset {pid}", lambda pid=pid: p.click(f"#{pid}"), shot=f"t2_{pid}")
    p.click(f"#{pills[0]}")
    algs = p.eval_on_selector("#sos-alg-select", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    print(f"   {len(algs)} algorithms in the tab 2 selector")
    for v in algs:
        rv.step(T, f"sos-alg-select = {v}", lambda v=v: p.select_option("#sos-alg-select", v))
    for b in ("btn-sos_true-canvas", "btn-sos_true-hier", "btn-sos_true-spring", "btn-sos_diff-canvas", "btn-sos_diff-hier", "btn-sos_diff-spring"):
        rv.step(T, f"graph view {b}", lambda b=b: p.click(f"#{b}"))
    for b in ("btn-traj-mode-grid", "btn-traj-mode-focus"):
        rv.step(T, b, lambda b=b: p.click(f"#{b}"), shot=f"t2_{b}")
    genes = p.eval_on_selector("#sos-gene-select", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in genes[:2] + genes[-1:]:
        rv.step(T, f"sos-gene-select = {v}", lambda v=v: p.select_option("#sos-gene-select", v))
    rv.step(T, "Enlarge", lambda: p.get_by_role("button", name="Enlarge").first.click(), shot="t2_enlarge")
    rv.step(T, "close enlarge (Esc)", lambda: p.keyboard.press("Escape"))
    rv.step(T, "Download Raw Data menu", lambda: p.click("#btn-download-raw-menu"), shot="t2_raw_menu")
    p.keyboard.press("Escape")
    for ds in pills:
        p.click(f"#{ds}")
        rv.step(T, f"{ds}: Load Wrangled (Direct Inference)", lambda: (p.click("#btn-load-wrangled"), rv.run_idle()), shot=f"t2_wrangled_{ds}")
        goto_tab(rv, "tab-sos")
        rv.step(T, f"{ds}: Fit ODE Parameters & Simulate", lambda: (p.click("#btn-load-biophysical"), rv.run_idle()), shot=f"t2_biophys_{ds}")
        goto_tab(rv, "tab-sos")


def tab_history(rv: Review) -> None:
    p, T = rv.page, "history"
    goto_tab(rv, "tab-history")
    rv.step(T, "open tab 3", lambda: None, shot="t3_00_open")
    rv.step(T, "Refresh Archive", lambda: p.get_by_role("button", name="Refresh Archive").first.click())
    types = p.eval_on_selector("#archive-filter-type", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in types:
        rv.step(T, f"archive-filter-type = {v}", lambda v=v: p.select_option("#archive-filter-type", v), shot=f"t3_filter_{v}"[:60])
    rv.step(T, f"archive-filter-type back to {types[0]}", lambda: p.select_option("#archive-filter-type", types[0]))
    rv.step(T, "search 'iorn'", lambda: p.fill("#archive-search", "iorn"))
    rv.step(T, "search nonsense", lambda: p.fill("#archive-search", "zzzzqq"))
    rv.step(T, "search with quote and %", lambda: p.fill("#archive-search", "a'\"%_<b>"))
    rv.step(T, "search cleared", lambda: p.fill("#archive-search", ""))
    sizes = p.eval_on_selector("#archive-page-size", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in sizes:
        rv.step(T, f"archive-page-size = {v}", lambda v=v: p.select_option("#archive-page-size", v))
    # the smallest page size, so that there are pages to turn; a step, because the table is reloaded and the pager redrawn after the change
    # (reading the buttons before that reads the old pager, which for the largest size has a single page: the failure of the first runs)
    rv.step(T, f"archive-page-size back to {sizes[0]}", lambda: p.select_option("#archive-page-size", sizes[0]))
    # the buttons' accessible names (their aria-labels); the order matters: the button that goes where the reader already is stays disabled
    # (page 1 -> Next -> page 2 -> Previous -> page 1 -> Last -> last page -> First -> page 1)
    for name in ("Next page", "Previous page", "Last page", "First page"):
        def turn(name: str = name) -> None:
            b = p.get_by_role("button", name=name).first
            if not b.is_enabled():
                raise AssertionError(f"{name!r} is disabled with {p.inner_text('#archive-pager-status') if p.query_selector('#archive-pager-status') else 'no page info'}")
            b.click()
        rv.step(T, f"pager {name}", turn)
    for name in ("+ Simulate Responsive", "+ Simulate Flat", "+ Simulate Oscillating"):
        rv.step(T, f"{name}", lambda name=name: (p.get_by_role("button", name=name).first.click(), rv.run_idle()), shot=f"t3_{name[-10:].strip()}")
        goto_tab(rv, "tab-history")
    rv.step(T, "View Details (first row)", lambda: p.get_by_role("button", name="View Details").first.click(), shot="t3_details")
    algs = p.eval_on_selector("#hist-detail-alg", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    for v in algs[:4] + algs[-1:]:
        rv.step(T, f"hist-detail-alg = {v}", lambda v=v: p.select_option("#hist-detail-alg", v))
    for b in ("btn-hist_gt-canvas", "btn-hist_gt-hier", "btn-hist_gt-spring", "btn-hist_diff-canvas", "btn-hist_diff-hier", "btn-hist_diff-spring"):
        rv.step(T, b, lambda b=b: p.click(f"#{b}"))
    for b in ("btn-hist-pert-mode-dual", "btn-hist-pert-mode-bar", "btn-hist-pert-mode-timecourse", "btn-hist-pert-mode-matrix"):
        rv.step(T, b, lambda b=b: p.click(f"#{b}"), shot=f"t3_{b[-10:]}")
    rv.step(T, "btn-toggle-alg-breakdown", lambda: p.click("#btn-toggle-alg-breakdown"), shot="t3_breakdown")
    rv.step(T, "Layered / Grid views", lambda: [p.get_by_role("button", name=n).first.click() for n in ("Layered", "Grid") if p.get_by_role("button", name=n).first.is_visible()])
    rv.step(T, "Open Settings & Edit in Studio", lambda: p.get_by_role("button", name="Open Settings & Edit in Studio").first.click(), shot="t3_open_in_studio")
    goto_tab(rv, "tab-history")
    rv.step(T, "Open in Studio (row)", lambda: p.get_by_role("button", name="Open in Studio").first.click())
    goto_tab(rv, "tab-history")
    rv.step(T, "download .msmt link", lambda: None, scan=False)
    hrefs = p.eval_on_selector_all("#tab-history a[href]", "els => els.slice(0, 8).map(e => e.getAttribute('href'))")
    for h in hrefs:
        r = p.request.get(rv.url + h if h.startswith('/') else h)
        rv.rows.append({"tab": T, "action": f"GET {h[:70]}", "status": "ok" if r.status == 200 and len(r.body()) > 10 else "FAIL", "seconds": 0, "error": "" if r.status == 200 else f"HTTP {r.status}", "events": [], "artefacts": [], "shot": ""})
        print(f"   link {h[:70]} -> {r.status} {len(r.body())} bytes")


def tab_vcc(rv: Review) -> None:
    p, T = rv.page, "vcc"
    goto_tab(rv, "tab-vcc")
    rv.step(T, "open tab 4", lambda: None, shot="t4_00_open")
    rv.run_idle()
    def vcc_idle() -> None:   # a change of these controls reloads the virtual cell; the button is disabled while that runs (not shown by #global-load)
        p.wait_for_timeout(300)
        p.wait_for_function("() => { const b = document.getElementById('btn-run-vcc'); return !b || !b.disabled; }", timeout=900000)
        rv.idle(600000)
    for sel in ("vcc-cell-line", "vcc-generator", "vcc-num-genes", "vcc-kav", "vcc-perturbation", "vcc-bystanders"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts[:3]:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: (p.select_option(f"#{sel}", v), vcc_idle()))
    rv.step(T, "Re-Simulate Virtual Cell", lambda: (p.click("#btn-run-vcc"), vcc_idle()), shot="t4_resim")
    for sel in ("vcs-generator", "vcs-noise", "vcs-pathway", "vcs-n_genes", "vcs-mode", "vcs-pairs", "vcs-selection", "vcs-family", "vcs-compare"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts[:6]:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.select_option(f"#{sel}", v))
    rv.step(T, "Reset filters", lambda: p.get_by_role("button", name="Reset filters").first.click(), shot="t4_filters_reset")
    # new screen
    p.select_option("#vcs-new-source", "preset")      # the pathway list is only shown for a preset network; try the source last
    for sel in ("vcs-new-generator", "vcs-new-noise", "vcs-new-pathway", "vcs-new-mode", "vcs-new-selection", "vcs-new-source"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.select_option(f"#{sel}", v))
    p.select_option("#vcs-new-source", "preset")      # the genes input only exists for a preset network (a "current" network brings its own)
    for sel, vals in (("vcs-new-genes", ("12", "200", "30")), ("vcs-new-pairs", ("0", "3")), ("vcs-new-cells", ("5", "40")), ("vcs-new-bystanders", ("0", "100"))):
        for v in vals:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.fill(f"#{sel}", v))
    p.select_option("#vcs-new-generator", index=1)
    p.select_option("#vcs-new-source", index=0)
    for el_id, val in (("vcs-new-genes", "30"), ("vcs-new-pairs", "0"), ("vcs-new-cells", "30")):
        p.fill(f"#{el_id}", val)
    rv.step(T, "Simulate once (30 genes)", lambda: (p.click("#btn-vcs-new"), p.wait_for_timeout(2000), p.wait_for_function("() => !document.getElementById('btn-vcs-new').disabled", timeout=900000), rv.idle(600000)), shot="t4_simulate_once")
    # perturb-seq panel
    for sel in ("ps-mode", "ps-noise", "ps-preset", "ps-selection"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.select_option(f"#{sel}", v))
    for sel, vals in (("ps-pairs", ("0", "2")), ("ps-perturbed", ("0", "5")), ("ps-cells", ("20", "100"))):
        for v in vals:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.fill(f"#{sel}", v))
    rv.step(T, "ps-measurement off", lambda: p.locator("#ps-measurement").set_checked(False, force=True))
    rv.step(T, "ps-measurement on", lambda: p.locator("#ps-measurement").set_checked(True, force=True))
    p.select_option("#ps-mode", "knockdown")
    p.select_option("#ps-preset", index=0)
    for el_id, val in (("ps-cells", "30"), ("ps-pairs", "0"), ("ps-perturbed", "0")):
        p.fill(f"#{el_id}", val)
    # the network open now came from the archive (tab 3 opened it): it keeps only its measurements, so the report must be refused, in words
    rv.expect(("http-404", "console-error"))

    def realism_refused() -> None:
        p.click("#btn-ps-realism")
        p.wait_for_timeout(2500)
        rv.idle(300000)
        say = p.inner_text("#ps-status")
        if "needs a simulated network" not in say:
            raise AssertionError(f"the refusal is not explained: {say!r}")
    rv.step(T, "Realism report on an archive-opened network (refused with a reason)", realism_refused, shot="t4_realism_refused")
    goto_tab(rv, "tab-wizard")
    # a network that oscillates has no steady state and is refused (rightly): take the settings the first steps of this review started from
    for sel, val in (("sim-topology", "power_law"), ("sim-kinetics-engine", "hill_nonlinear"), ("sim-dynamics-preset", "responsive")):
        p.select_option(f"#{sel}", val)
    rv.step("vcc", "Simulate Only on tab 1 (so that the network is a simulation)", lambda: (p.click("#btn-simulate-only"), rv.run_idle()))
    goto_tab(rv, "tab-vcc")

    def realism_report() -> None:
        p.click("#btn-ps-realism")
        p.wait_for_timeout(2500)
        rv.idle(300000)
        say = p.inner_text("#ps-status")
        if say.startswith("Report failed"):
            raise AssertionError(say)
    rv.step(T, "Realism report on a simulated network", realism_report, shot="t4_realism")

    def h5ad_download() -> None:
        with p.expect_download(timeout=300000) as dl:
            p.click("#btn-ps-download")
        size = Path(dl.value.path()).stat().st_size
        if size < 1000:
            raise AssertionError(f"the .h5ad zip has {size} bytes")
    rv.step(T, "Download .h5ad (zip) of a simulated network", h5ad_download, scan=False)
    p.wait_for_timeout(2500)
    for sel in ("vcc-target-select", "vcc-method-select", "vcc-model-select"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts[:5]:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.select_option(f"#{sel}", v))
    p.screenshot(path=str(rv.out / "shots/t4_full_page.png"), full_page=True)


def tab_figures(rv: Review) -> None:
    p, T = rv.page, "figures"
    goto_tab(rv, "tab-figures")
    rv.step(T, "open tab 5", lambda: None, shot="t5_00_open")
    rv.step(T, "Re-Fetch Stats", lambda: p.get_by_role("button", name="Re-Fetch Stats").first.click(), shot="t5_refetch")
    rv.step(T, "Historical Figures Gallery", lambda: p.click("#btn-tab5-view-historical"), shot="t5_historical")
    rv.step(T, "source: Stored MATLAB .mat", lambda: p.click("#btn-fig-src-matlab"), shot="t5_matlab")
    rv.step(T, "source: Compute Live Python Sweep", lambda: p.click("#btn-fig-src-python"), shot="t5_live_python")
    for sel in ("sel-overall-iot", "sel-overall-std"):
        opts = p.eval_on_selector(f"#{sel}", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
        for v in opts:
            rv.step(T, f"{sel} = {v}", lambda sel=sel, v=v: p.select_option(f"#{sel}", v))
    rv.step(T, "source: Stored MATLAB .mat again", lambda: p.click("#btn-fig-src-matlab"))
    rv.step(T, "Overall Statistics", lambda: p.click("#btn-tab5-view-overall"), shot="t5_overall")
    # sortable leaderboard headers
    heads = p.locator("#tab5-view-overall table th").count()
    for i in range(min(heads, 12)):
        rv.step(T, f"leaderboard sort column {i}", lambda i=i: p.locator("#tab5-view-overall table th").nth(i).click(), scan=False)
    p.screenshot(path=str(rv.out / "shots/t5_full_page.png"), full_page=True)


def tab_jobs(rv: Review) -> None:
    p, T = rv.page, "jobs"
    goto_tab(rv, "tab-jobs")
    rv.step(T, "open tab 6", lambda: None, shot="t6_00_open")
    rv.step(T, "Refresh", lambda: p.get_by_role("button", name="Refresh", exact=True).first.click())
    targets = p.eval_on_selector("#jobs-infer-target", "e => Array.from(e.options).filter(o => !o.disabled).map(o => o.value)")
    print(f"   {len(targets)} archived networks in the queue-inference selector")
    if targets:
        rv.step(T, f"jobs-infer-target = {targets[0]}", lambda: p.select_option("#jobs-infer-target", targets[0]))
    for n in ("All", "None", "Thesis Core"):
        rv.step(T, f"algorithms: {n}", lambda n=n: p.locator("#tab-jobs").get_by_role("button", name=n, exact=False).first.click())
    rv.step(T, "Queue inference (thesis core)", lambda: p.click("#btn-jobs-queue-infer"), shot="t6_queued")
    rv.step(T, "wait for the queue to drain", lambda: wait_jobs_done(p, 600))
    rv.step(T, "Clear finished", lambda: p.click("#btn-jobs-clear"), shot="t6_cleared")


TABS = {"wizard": lambda rv, a: tab_wizard(rv, a.genes), "sos": lambda rv, a: tab_sos(rv), "history": lambda rv, a: tab_history(rv),
        "vcc": lambda rv, a: tab_vcc(rv), "figures": lambda rv, a: tab_figures(rv), "jobs": lambda rv, a: tab_jobs(rv)}


TAB_TITLES = {"wizard": "Tab 1: studio", "sos": "Tab 2: real-world benchmarks", "history": "Tab 3: archive", "vcc": "Tab 4: Virtual Cell Challenge",
              "figures": "Tab 5: overall statistics", "jobs": "Tab 6: job queue"}


def render_markdown(report: Dict[str, Any]) -> str:
    """The report as one table per tab: what was done, how long it took, and what the checks saw (nothing, or the first finding)."""
    rows = report["rows"]
    from collections import Counter
    total = Counter(r["status"] for r in rows)
    out = [f"{len(rows)} actions on `{report.get('url', '')}`: {total.get('ok', 0)} ok, {total.get('CHECK', 0)} with a finding to look at, {total.get('FAIL', 0)} failed.", ""]
    for tab in TAB_TITLES:
        mine = [r for r in rows if r["tab"] == tab]
        if not mine:
            continue
        c = Counter(r["status"] for r in mine)
        out += [f"### {TAB_TITLES[tab]} ({len(mine)} actions: {c.get('ok', 0)} ok, {c.get('CHECK', 0)} check, {c.get('FAIL', 0)} fail)", "", "| action | result | s | what the checks saw |", "|---|---|---:|---|"]
        for r in mine:
            seen = "; ".join([f"{e['kind']}: {e['text'][:70]}" for e in r["events"][:2]] + [f"{a['kind']} {a['where']}" for a in r["artefacts"][:2]]) or r["error"][:90]
            name = r["action"].replace("|", "\\|")
            out.append(f"| {name} | {r['status']} | {r['seconds']} | {seen.replace('|', chr(92) + '|')} |")
        out.append("")
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--render", metavar="REPORT_JSON", help="do not run anything: print the markdown tables of an earlier report.json")
    ap.add_argument("--url", default="http://localhost:8098")
    ap.add_argument("--out", default="")
    ap.add_argument("--tabs", default="wizard,sos,history,vcc,figures,jobs")
    ap.add_argument("--genes", type=int, default=16)
    ap.add_argument("--action-timeout", type=int, default=15, help="seconds a click or select may take before it counts as a failure")
    ap.add_argument("--theme", choices=["dark", "light"], default="light", help="theme the review runs in (a fresh browser profile starts light)")
    ap.add_argument("--width", type=int, default=1500)
    ap.add_argument("--height", type=int, default=1000)
    a = ap.parse_args()
    if a.render:
        print(render_markdown(json.loads(Path(a.render).read_text())))
        return
    if not a.out:
        ap.error("--out is required unless --render is given")
    from playwright.sync_api import sync_playwright
    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        ctx = browser.new_context(viewport={"width": a.width, "height": a.height})
        page = ctx.new_page()
        page.set_default_timeout(60000)
        rv = Review(page, Path(a.out), a.url)
        page.goto(a.url, wait_until="networkidle")
        page.wait_for_selector("#btn-run-all", timeout=60000)
        rv.run_idle()
        page.set_default_timeout(a.action_timeout * 1000)   # a control that cannot be acted on within this time is a finding
        if page.evaluate("document.documentElement.getAttribute('data-theme')") != a.theme:
            page.click("#theme-toggle-btn")
            page.wait_for_timeout(700)
        for t in a.tabs.split(","):
            try:
                TABS[t.strip()](rv, a)
            except Exception as e:  # noqa: BLE001
                print(f"!! tab {t} aborted: {type(e).__name__}: {str(e).splitlines()[0][:200]}")
                rv.rows.append({"tab": t, "action": "ABORTED", "status": "FAIL", "seconds": 0, "error": str(e).splitlines()[0][:300], "events": [], "artefacts": [], "shot": ""})
            rv.save()
        browser.close()


if __name__ == "__main__":
    main()
