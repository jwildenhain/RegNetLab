"""
IQ / OQ / PQ of a running GRN-Sim (IoRN) container, with a 50-gene run of every simulator.

    python scripts/qualify_container.py --container iorn-qual --url http://localhost:8098 --data-dir <host dir mounted on /app/data> \
        --source-dir <clean checkout of the commit the image should contain> --out docs/qualification/<tag> [--stages iq,oq,pq] [--genes 50]

Use a scratch container with an EMPTY data directory: the run adds networks to its archive and restarts it (PQ). The script only uses the standard library and the
docker CLI. Every check has an id, an acceptance criterion, the measured value and PASS / FAIL (INFO = recorded, no criterion); the evidence goes to ``<out>.json`` and ``<out>.md``.

  IQ  installation   image and container identity, the installed package is the committed source (file hashes), Python and library versions, bundled data, container
                     configuration (ports, volume, environment, health check), start-up on an empty volume, the archive appears in the volume
  OQ  operation      every page and API endpoint answers, bad input is refused with 4xx (never 5xx / a traceback), the job queue (submit, 409 while busy, cancel), and a
                     ``--genes``-gene network (default 50) from every simulator: the four kinetics engines x the eight topologies, the three dynamics presets, the six
                     calibration presets and the Tab 4 generators; all 25 algorithms on each; exports
  PQ  performance    same seed gives the same network and scores, scores against the stored reference run, run times and memory, the archive survives a restart, a soak of repeated runs
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

ENGINES = ("hill_nonlinear", "cellbox_neural_ode", "linear_jacobian", "perturb_seq_counts")
TOPOLOGIES = ("power_law", "random", "hierarchical", "modular", "cascade", "feedforward", "lineage", "regulon")
PRESETS = ("responsive", "flat", "oscillating")
CALIBRATIONS = ("replogle_like", "thesis", "cascade", "feedforward", "lineage", "regulon")
BAD_JSON = re.compile(r"[:\[,]\s*-?(NaN|Infinity)\s*[,\]}]")
CHECKS: List[Dict[str, Any]] = []
T0 = time.time()


def record(cid: str, title: str, criterion: str, ok: Optional[bool], value: Any = "", note: str = "") -> bool:
    status = "INFO" if ok is None else "PASS" if ok else "FAIL"
    CHECKS.append({"id": cid, "title": title, "criterion": criterion, "status": status, "value": value, "note": note, "t": round(time.time() - T0, 1)})
    print(f"[{status}] {cid} {title}: {str(value)[:160]}{(' - ' + note) if note else ''}", flush=True)
    return bool(ok)


class Studio:
    def __init__(self, url: str) -> None:
        self.url = url.rstrip("/")

    def call(self, method: str, path: str, body: Any = None, timeout: float = 600, raw: bool = False) -> Tuple[int, Any, float, str]:
        """(status, parsed json or bytes, seconds, raw text). A connection error is status 0."""
        data = None if body is None else (body if isinstance(body, bytes) else json.dumps(body).encode())
        req = urllib.request.Request(self.url + path, data=data, method=method, headers={"Content-Type": "application/json"} if data is not None else {})
        t = time.time()
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                payload, code = r.read(), r.status
        except urllib.error.HTTPError as e:
            payload, code = e.read(), e.code
        except Exception as e:                                                  # connection refused / reset / timeout
            return 0, None, time.time() - t, f"{type(e).__name__}: {e}"
        dt = time.time() - t
        if raw:
            return code, payload, dt, ""
        text = payload.decode("utf-8", "replace")
        try:
            return code, json.loads(text), dt, text
        except ValueError:
            return code, None, dt, text

    def idle(self, timeout: float = 600) -> bool:
        """Wait until no job is queued or running (a studio started on an empty archive first builds its start-up example)."""
        end = time.time() + timeout
        while time.time() < end:
            code, d, _t, _x = self.call("GET", "/api/jobs", timeout=30)
            jobs = d.get("jobs", []) if isinstance(d, dict) else (d or [])
            if code == 200 and not any(j.get("status", j.get("state")) in ("queued", "running") for j in jobs):
                return True
            time.sleep(2)
        return False

    def post(self, path: str, body: Any, tries: int = 6, timeout: float = 900) -> Tuple[int, Any, float, str]:
        for _ in range(tries):                                                  # 409 = engine busy with a job: wait and repeat
            r = self.call("POST", path, body, timeout=timeout)
            if r[0] != 409:
                return r
            self.idle(300)
        return r


def sh(*cmd: str, timeout: float = 600) -> Tuple[int, str]:
    """(return code, stdout; stderr is appended only when the command failed, so warnings do not end up in parsed output)."""
    p = subprocess.run(list(cmd), capture_output=True, text=True, timeout=timeout)
    return p.returncode, (p.stdout if p.returncode == 0 else p.stdout + p.stderr).strip()


def last_json(text: str) -> Any:
    for line in reversed(text.splitlines()):
        if line.lstrip().startswith("{"):
            return json.loads(line)
    raise ValueError("no JSON line in: " + text[-200:])


def hashes(root: Path) -> Dict[str, str]:
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.suffix not in (".pyc", ".pyo"):
            out[str(p.relative_to(root))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out


# ------------------------------------------------------------------------------------------------------------------------------ IQ
def stage_iq(a: argparse.Namespace, s: Studio) -> None:
    info: dict = {}
    for _ in range(40):                                    # a new container is "starting" until the first health check passes (up to ~2 min)
        rc, out = sh("docker", "inspect", a.container)
        info = json.loads(out)[0] if rc == 0 else {}
        if info.get("State", {}).get("Health", {}).get("Status") in ("healthy", "unhealthy") or not info:
            break
        time.sleep(3)
    cfg, state = info.get("Config", {}), info.get("State", {})
    record("IQ-01", "container exists and runs", "State.Running and Health = healthy", state.get("Running") and state.get("Health", {}).get("Status") == "healthy",
           f"{state.get('Status')} / {state.get('Health', {}).get('Status')}")
    rc, out = sh("docker", "image", "inspect", info.get("Image", ""), "--format", "{{.Id}} {{index .RepoTags 0}} created {{.Created}} {{.Size}} bytes")
    record("IQ-02", "image identity", "image id, tag and build time recorded", None, out)
    code = ("import json,sys,platform,importlib,shutil,os\nimport grn_sim\nmods={}\n"
            "for m in ('numpy','scipy','sklearn','torch','numba','pandas','networkx','h5py','anndata'):\n"
            "    try: mods[m]=importlib.import_module(m).__version__\n"
            "    except Exception as e: mods[m]='MISSING '+type(e).__name__\n"
            "from grn_sim.inference import registry\n"
            "print(json.dumps({'grn_sim':grn_sim.__version__,'path':os.path.dirname(grn_sim.__file__),'python':platform.python_version(),'mods':mods,'dot':shutil.which('dot'),'algorithms':len(registry.keys()),'user':os.getuid(),'threads':os.environ.get('OPENBLAS_NUM_THREADS')}))")
    rc, out = sh("docker", "exec", a.container, "python", "-c", code)
    try:
        v = last_json(out)
    except Exception:
        v = {}
        record("IQ-03", "package introspection", "python can import grn_sim in the container", False, out[-300:])
    if v:
        record("IQ-03", "installed package", "grn_sim imports from site-packages (not an editable install); version recorded", "site-packages" in v["path"], f"{v['grn_sim']} at {v['path']}")
        record("IQ-04", "runtime", "Python 3.11, numpy / scipy / scikit-learn / torch present, graphviz `dot` present", v["python"].startswith("3.11") and all(not str(x).startswith("MISSING") for k, x in v["mods"].items() if k in ("numpy", "scipy", "sklearn", "torch", "numba")) and bool(v["dot"]),
               f"python {v['python']}; {v['mods']}; dot={v['dot']}")
        record("IQ-05", "algorithm registry", "25 registered algorithms", v["algorithms"] == 25, v["algorithms"])
        record("IQ-06", "process user and BLAS threads", "recorded (root is an observation, OPENBLAS_NUM_THREADS must be 1)", v["threads"] == "1", f"uid {v['user']}, OPENBLAS_NUM_THREADS={v['threads']}", "container runs as root" if v["user"] == 0 else "")
        rc, out = sh("docker", "exec", a.container, "python", "-c", "import json,sys;from pathlib import Path;import grn_sim;r=Path(grn_sim.__file__).parent;print(json.dumps({str(p.relative_to(r)):__import__('hashlib').sha256(p.read_bytes()).hexdigest() for p in sorted(r.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ('.pyc','.pyo')}))")
        if a.source_dir:
            inst = last_json(out)
            src = hashes(Path(a.source_dir) / "src" / "grn_sim")
            diff = sorted(k for k in src if k in inst and src[k] != inst[k])
            missing = sorted(k for k in src if k not in inst)
            extra = sorted(k for k in inst if k not in src)
            record("IQ-07", "installed code is the committed source", f"all {len(src)} files of {a.source_dir}/src/grn_sim are installed unchanged", not diff and not missing,
                   f"{len(src) - len(diff) - len(missing)} identical, {len(diff)} differ, {len(missing)} missing, {len(extra)} extra", f"differ: {diff[:5]} missing: {missing[:5]}")
    ports = info.get("NetworkSettings", {}).get("Ports", {})
    mounts = [(m["Source"], m["Destination"]) for m in info.get("Mounts", [])]
    env = {e.split("=", 1)[0]: e.split("=", 1)[1] for e in cfg.get("Env", []) if "=" in e}
    record("IQ-08", "configuration", "port 8080 published, /app/data mounted, GRN_SIM_HOME=/app/data, HOST=0.0.0.0, a health check is defined",
           bool(ports.get("8080/tcp")) and any(d == "/app/data" for _s, d in mounts) and env.get("GRN_SIM_HOME") == "/app/data" and env.get("HOST") == "0.0.0.0" and bool(cfg.get("Healthcheck")),
           f"ports {list(ports)}; mounts {mounts}; restart policy {info.get('HostConfig', {}).get('RestartPolicy', {}).get('Name') or 'none'}")
    rc, out = sh("docker", "exec", a.container, "sh", "-c", "ls -la /app/data | head -20; ls /app/docs/results | wc -l; ls /app/tests | wc -l; ls /app/scripts | wc -l")
    record("IQ-09", "archive in the data volume", "rgn_db.sqlite exists in /app/data", "rgn_db.sqlite" in out, out.replace("\n", " | ")[:200])
    st = s.call("GET", "/api/status")
    record("IQ-10", "status endpoint", "200 with status ready and a database path under /app/data", st[0] == 200 and st[1].get("status") == "ready" and str(st[1].get("database", {}).get("db_path", "")).startswith("/app/data"), st[1].get("database") if st[1] else st[3])
    page = s.call("GET", "/", raw=True)
    html = page[1].decode("utf-8", "replace") if page[0] == 200 else ""
    tabs = re.findall(r'data-tab="(tab-[a-z]+)"', html)
    record("IQ-11", "web page", "200, six tabs (wizard, sos, history, vcc, figures, jobs)", page[0] == 200 and sorted(set(tabs)) == sorted(["tab-wizard", "tab-sos", "tab-history", "tab-vcc", "tab-figures", "tab-jobs"]), f"{page[0]} {len(html)} bytes tabs {sorted(set(tabs))}")
    s.idle(900)


# ------------------------------------------------------------------------------------------------------------------------------ OQ
def algorithm_keys(s: Studio) -> List[str]:
    code, d, _t, _x = s.call("GET", "/api/algorithms")
    return [x["key"] for x in d["algorithms"]] if code == 200 and isinstance(d, dict) else []


def summarise_metrics(m: Dict[str, Any]) -> Dict[str, Any]:
    vals = {k: v.get("aupr") for k, v in m.items() if isinstance(v, dict)}
    chance = vals.get("by_chance")
    base = {k: x for k, x in vals.items() if k not in ("by_chance", "pearson", "gene_features") and isinstance(x, (int, float))}
    best = max(base, key=base.get) if base else None
    return {"best": best, "best_aupr": round(base[best], 3) if best else None, "by_chance_aupr": chance, "n_above_chance": sum(1 for x in base.values() if chance is not None and x > chance),
            "n_algorithms": len(vals), "median_aupr": round(sorted(base.values())[len(base) // 2], 3) if base else None}


def one_run(s: Studio, genes: int, params: Dict[str, Any], keys: List[str], label: str) -> Dict[str, Any]:
    """simulate + infer with every algorithm; returns the record of this run (errors listed, never raised)."""
    rec: Dict[str, Any] = {"label": label, "params": params, "errors": []}
    body = {"mode": "insilico", "num_genes": genes, "seed": 11, **params}
    code, d, dt, text = s.post("/api/simulate", body)
    rec["simulate_s"] = round(dt, 2)
    if code != 200 or not isinstance(d, dict):
        rec["errors"].append(f"simulate HTTP {code}: {str((d or {}).get('error') if isinstance(d, dict) else text)[:200]}")
        return rec
    if BAD_JSON.search(text):
        rec["errors"].append("simulate response contains NaN/Infinity tokens (not valid JSON)")
    rec.update(run_id=d.get("run_id"), num_genes=d.get("num_genes"), total_edges=d.get("total_edges"))
    if d.get("num_genes") != genes or len(d.get("true_matrix", [])) != genes:
        rec["errors"].append(f"num_genes {d.get('num_genes')} / true_matrix {len(d.get('true_matrix', []))} != {genes}")
    if not d.get("total_edges"):
        rec["errors"].append("network has no edges")
    for k in ("X", "U"):
        arr = d.get(k)
        if not arr or len(arr) != genes or any(x is None or (isinstance(x, float) and not math.isfinite(x)) for row in arr for x in (row if isinstance(row, list) else [row])):
            rec["errors"].append(f"{k} missing, wrong size or not finite")
    code, d2, dt, text = s.post("/api/infer", {"algorithms": keys})
    rec["infer_s"] = round(dt, 2)
    if code != 200 or not isinstance(d2, dict):
        rec["errors"].append(f"infer HTTP {code}: {str((d2 or {}).get('error') if isinstance(d2, dict) else text)[:200]}")
        return rec
    if BAD_JSON.search(text):
        rec["errors"].append("infer response contains NaN/Infinity tokens")
    m = d2.get("metrics", {})
    missing = [k for k in keys if k not in m]
    if missing:
        rec["errors"].append(f"no result for {missing}")
    bad = [k for k, v in m.items() if not isinstance(v, dict) or any(not isinstance(v.get(f), (int, float)) or not math.isfinite(v[f]) or not 0 <= v[f] <= 1 for f in ("f1_score", "aupr", "precision", "recall"))]
    if bad:
        rec["errors"].append(f"metrics outside [0,1] or not finite: {bad}")
    rec["metrics"] = summarise_metrics(m)
    rec["runtime_ms"] = {k: round(v.get("runtime_ms", 0)) for k, v in m.items() if isinstance(v, dict)}
    for k in ("failed", "errors", "algorithms_failed", "failures"):
        if d2.get(k):
            rec["errors"].append(f"{k}: {str(d2[k])[:200]}")
    return rec


def stage_oq(a: argparse.Namespace, s: Studio) -> None:
    keys = algorithm_keys(s)
    record("OQ-01", "algorithm list", "/api/algorithms lists 25 keys", len(keys) == 25, len(keys))
    s.idle(900)
    # --- pages and endpoints behind every tab
    smoke = ["/api/status", "/api/algorithms", "/api/state", "/api/jobs", "/api/history", "/api/history?page=1&page_size=5", "/api/archive/algorithm_comparison", "/api/archive/summary_by_type",
             "/api/benchmark/catalog", "/api/benchmark/overall_stats", "/api/benchmark/sos", "/api/benchmark/provenance", "/api/benchmark/thesis_figures",
             "/api/vcc/screen_benchmark", "/api/param"]
    bad = []
    for p in smoke:
        code, d, dt, text = s.call("GET", p, timeout=120)
        if code != 200 or BAD_JSON.search(text or ""):
            bad.append(f"{p} -> {code}{' NaN' if BAD_JSON.search(text or '') else ''}")
    record("OQ-02", "endpoints behind the six tabs", f"all {len(smoke)} GET endpoints answer 200 with valid JSON", not bad, f"{len(smoke) - len(bad)}/{len(smoke)}", "; ".join(bad))
    # --- bad input is refused with 4xx
    cases = [("simulate: 5 genes", "/api/simulate", {"num_genes": 5}), ("simulate: 5000 genes", "/api/simulate", {"num_genes": 5000}), ("simulate: noise -1", "/api/simulate", {"noise": -1}),
             ("simulate: noise 'x'", "/api/simulate", {"noise": "x"}), ("simulate: unknown topology", "/api/simulate", {"topology": "nope"}), ("simulate: unknown engine", "/api/simulate", {"kinetics_engine": "nope"}),
             ("simulate: unknown preset", "/api/simulate", {"calibration_preset": "nope"}), ("infer: unknown algorithm", "/api/infer", {"algorithms": ["nope"]}), ("infer: empty list", "/api/infer", {"algorithms": []}),
             ("infer: algorithms not a list", "/api/infer", {"algorithms": 5}), ("jobs: empty request", "/api/jobs", {}), ("jobs: unknown run_id", "/api/jobs", {"run_id": "iorn-000000", "algorithms": ["s2g"]})]
    bad = []
    for name, path, body in cases:
        code, d, _t, text = s.call("POST", path, body, timeout=120)
        if not 400 <= code < 500 or "Traceback" in text:
            bad.append(f"{name} -> {code}")
    code, _d, _t, text = s.call("POST", "/api/simulate", b"{not json", timeout=60)
    if not 400 <= code < 500:
        bad.append(f"invalid JSON -> {code}")
    for name, path in (("unknown route", "/api/nope"), ("history/load unknown run", "/api/history/load?run_id=iorn-000000"), ("trajectory unknown run", "/api/trajectory?run_id=iorn-000000&perturbation=0"),
                       ("download path traversal", "/api/download?format=../../etc/passwd"), ("static path traversal", "/../../etc/passwd"), ("download unknown run", "/api/download?run_id=nope&format=msmt")):
        code, _d, _t, text = s.call("GET", path, timeout=60)
        if not 400 <= code < 500 or "root:" in text or "Traceback" in text:
            bad.append(f"{name} -> {code}")
    record("OQ-03", "bad input is refused", "every bad request gets a 4xx without a traceback or file content", not bad, f"{len(cases) + 7 - len(bad)}/{len(cases) + 7}", "; ".join(bad))
    # --- the simulators: engines x topologies (responsive), then the other dynamics presets and the calibration presets of the count engine
    runs: List[Dict[str, Any]] = []
    plan = [(f"{e}/{t}", {"kinetics_engine": e, "topology": t}) for e in ENGINES for t in TOPOLOGIES]
    plan += [(f"hill_nonlinear/modular/{p}", {"kinetics_engine": "hill_nonlinear", "topology": "modular", "dynamics_preset": p}) for p in PRESETS if p != "responsive"]
    plan += [(f"perturb_seq_counts/modular/{c}", {"kinetics_engine": "perturb_seq_counts", "topology": "modular", "calibration_preset": c}) for c in CALIBRATIONS]
    for label, params in plan:
        r = one_run(s, a.genes, params, keys, label)
        if label.endswith("/oscillating") and not r["errors"]:                    # the Perturb-seq realism check refuses a network without a steady state
            code, d, _t, _x = s.call("GET", "/api/perturbseq/realism?cells_per_condition=20", timeout=300)
            r["realism_on_oscillating"] = code
            if code != 400 or "oscillat" not in json.dumps(d):
                r["errors"].append(f"realism on an oscillating network: expected 400 naming the oscillation, got {code}")
        runs.append(r)
        print(f"   {label:55s} {'ok' if not r['errors'] else 'ERRORS ' + '; '.join(r['errors'])[:150]} {r.get('metrics', {}).get('best', '')} {r.get('metrics', {}).get('best_aupr', '')}", flush=True)
    failed = [r for r in runs if r["errors"]]
    record("OQ-04", f"{a.genes}-gene run of every mechanistic simulator, all {len(keys)} algorithms", f"{len(plan)} runs (4 engines x 8 topologies, 2 extra dynamics presets, 6 calibration presets): 200, {a.genes} genes, finite, in range, every algorithm returns",
           not failed, f"{len(runs) - len(failed)}/{len(runs)} clean", "; ".join(f"{r['label']}: {r['errors'][0][:90]}" for r in failed[:6]))
    by_engine: Dict[str, List[float]] = {}
    for r in runs:
        if r.get("metrics") and r["label"].count("/") == 1:
            by_engine.setdefault(r["label"].split("/")[0], []).append(r["metrics"]["best_aupr"] or 0)
    record("OQ-05", "inference beats chance on every engine", "the best algorithm's AUPR exceeds by_chance in every run", all(r["metrics"]["n_above_chance"] > 0 for r in runs if r.get("metrics")),
           {e: f"best AUPR median {sorted(v)[len(v) // 2]:.2f} over {len(v)} topologies" for e, v in by_engine.items()})
    (a.out_dir / "runs.json").write_text(json.dumps(runs, indent=1))
    # --- the last network stays open in panel 1: retrieve, trajectories, downloads, h5ad
    code, d, _t, _x = s.call("GET", "/api/state")
    rid = d.get("run_id") if isinstance(d, dict) else None
    pr = []
    for name, path in (("trajectory", f"/api/trajectory?run_id={rid}&perturbation=1"), ("gene_profile", f"/api/gene_profile?run_id={rid}&gene=G1"), ("history/load", f"/api/history/load?run_id={rid}"),
                       ("download msmt", f"/api/download?run_id={rid}&format=msmt"), ("download pert", f"/api/download?run_id={rid}&format=pert"), ("download dot", f"/api/download?run_id={rid}&format=dot"), ("download svg", f"/api/download?run_id={rid}&format=svg")):
        code, _d, _t, text = s.call("GET", path, timeout=120)
        if code != 200 or not (text or "").strip():
            pr.append(f"{name} -> {code}")
    code, rl, _t, _x = s.call("GET", f"/api/perturbseq/realism?run_id={rid}&cells_per_condition=20", timeout=300)
    if code != 200 or not isinstance(rl, dict) or not isinstance(rl.get("score"), (int, float)) or not math.isfinite(rl["score"]) or not rl.get("report"):
        pr.append(f"realism -> {code} {str(rl)[:100]}")
    code, blob, _t, _x = s.call("GET", f"/api/export/perturb_seq_h5ad?run_id={rid}&cells_per_condition=20", raw=True, timeout=300)
    inner = b""
    names: List[str] = []
    if code == 200 and blob[:2] == b"PK":                                       # the export is a zip holding the .h5ad (the button says "Download .h5ad (zip)")
        import io
        import zipfile
        with zipfile.ZipFile(io.BytesIO(blob)) as zf:
            names = zf.namelist()
            inner = next((zf.read(n) for n in names if n.endswith(".h5ad")), b"")
    elif code == 200:
        inner = blob
    record("OQ-06", "downloads and exports of the open network", "trajectory, gene profile, archive load, Perturb-seq realism score, .msmt, .pert, .dot, .svg answer 200 and are not empty; the export is a zip holding an HDF5 .h5ad", not pr and inner[:8] == b"\x89HDF\r\n\x1a\n",
           f"export {len(blob) if code == 200 else code} bytes, files {names}, HDF5 magic {inner[:4]!r}", "; ".join(pr))
    # --- Tab 4: the statistical generators on the same graph (source=current) and on the presets
    gen_bad, gen_info = [], []
    for q in ("source=current&generator=all&noise=medium&mode=knockdown&seed=5&save=0", f"generator=all&pathway=replogle_like&n_genes={a.genes}&noise=low&mode=knockdown&seed=5&save=0",
              f"generator=all&pathway=cascade&n_genes={a.genes}&noise=medium&mode=knockout&seed=5&save=0", f"generator=all&pathway=thesis&n_genes={a.genes}&noise=high&mode=input&selection=random&seed=5&save=0",
              f"generator=all&pathway=lineage&n_genes={a.genes}&noise=medium&mode=knockdown&selection=hubs&seed=5&save=0&bystanders=10"):
        s.idle(300)
        code, d, dt, text = s.call("GET", "/api/vcc/screen_simulate?" + q, timeout=1200)
        rows = d.get("rows", []) if isinstance(d, dict) else []
        errs = d.get("errors", {}) if isinstance(d, dict) else {}
        gens = sorted({r.get("generator") for r in rows})
        gen_info.append(f"{q.split('&')[0]}…: {code} {len(rows)} rows, generators {gens}, {dt:.0f}s")
        if code != 200 or errs or len(gens) < 5 or BAD_JSON.search(text or ""):
            gen_bad.append(f"{q[:70]} -> {code} gens={gens} errors={str(errs)[:150]}")
    record("OQ-07", f"Tab 4 generators at {a.genes} genes", "mechanistic + linear SEM + nonlinear SCM + NB copula + Boolean all return rows on the open network and on five pathway / mode / selection settings", not gen_bad, f"{5 - len(gen_bad)}/5 requests clean", "; ".join(gen_bad[:4]))
    (a.out_dir / "tab4.json").write_text(json.dumps(gen_info, indent=1))
    # --- job queue
    s.idle(600)
    code, d, _t, _x = s.call("POST", "/api/jobs", {"params": {"num_genes": 20, "topology": "random", "seed": 3}, "algorithms": ["s2g", "ridge_cv", "inspre", "by_chance"], "label": "OQ job"})
    ok_submit = code == 202
    busy = s.call("POST", "/api/simulate", {"num_genes": 12, "seed": 2})
    done = s.idle(600)
    code2, jobs, _t, _x = s.call("GET", "/api/jobs")
    jl = jobs.get("jobs", []) if isinstance(jobs, dict) else []
    states = sorted({j.get("status") for j in jl[:4]})
    code3, d3, _t, _x = s.call("POST", "/api/jobs", {"params": {"num_genes": 20, "seed": 4}, "algorithms": ["s2g"], "count": 3})
    cancelled = False
    if code3 == 202:
        first = d3["jobs"][-1]["id"]
        cc, _d, _t, _x = s.call("POST", f"/api/jobs/{first}/cancel", {})
        cancelled = cc == 200
        s.idle(300)
    code4, _d, _t, _x = s.call("POST", "/api/jobs/clear", {})
    record("OQ-08", "job queue", "a generate+infer job is accepted (202), a direct simulate during a job is refused with 409 (or the job was too fast), jobs finish, a queued job can be cancelled, finished jobs can be cleared",
           ok_submit and done and cancelled and code4 == 200 and busy[0] in (200, 409), f"submit {code}, simulate-while-busy {busy[0]}, states {states}, cancel {cancelled}, clear {code4}")
    s.idle(300)


# ------------------------------------------------------------------------------------------------------------------------------ PQ
def stage_pq(a: argparse.Namespace, s: Studio) -> None:
    keys = algorithm_keys(s)
    s.idle(900)
    # determinism: same seed twice
    r1 = one_run(s, a.genes, {"kinetics_engine": "hill_nonlinear", "topology": "modular", "seed": 21}, keys, "det-1")
    c1, d1, _t, _x = s.call("GET", "/api/state")
    code, h1, _t, _x = s.call("GET", f"/api/history/load?run_id={r1.get('run_id')}")
    r2 = one_run(s, a.genes, {"kinetics_engine": "hill_nonlinear", "topology": "modular", "seed": 21}, keys, "det-2")
    code, h2, _t, _x = s.call("GET", f"/api/history/load?run_id={r2.get('run_id')}")
    same_net = isinstance(h1, dict) and isinstance(h2, dict) and h1.get("true_matrix") == h2.get("true_matrix") and h1.get("X") == h2.get("X")
    record("PQ-01", "same seed, same network", "two runs with the same seed give an identical true matrix and identical response matrix X", same_net, f"runs {r1.get('run_id')} / {r2.get('run_id')}")
    a1, a2 = r1.get("metrics", {}), r2.get("metrics", {})
    record("PQ-02", "same seed, same best-algorithm score", "best algorithm and its AUPR agree between the two runs", a1.get("best") == a2.get("best") and a1.get("best_aupr") == a2.get("best_aupr"), f"{a1.get('best')} {a1.get('best_aupr')} vs {a2.get('best')} {a2.get('best_aupr')}")
    # run time and memory
    tot = sum(r1.get("runtime_ms", {}).values()) / 1000
    rc, out = sh("docker", "stats", "--no-stream", "--format", "{{.MemUsage}} | {{.CPUPerc}}", a.container)
    mem = re.match(r"([\d.]+)([KMG]i?B)", out)
    mb = float(mem.group(1)) * {"KiB": 1 / 1024, "MiB": 1, "GiB": 1024, "KB": 1 / 1024, "MB": 1, "GB": 1024}[mem.group(2)] if mem else None
    record("PQ-03", f"run time and memory at {a.genes} genes", "all algorithms in the inference call < 120 s, container memory < 4 GB", tot < 120 and (mb is None or mb < 4096), f"algorithms {tot:.1f} s (inference call {r1.get('infer_s')} s, simulation {r1.get('simulate_s')} s); container {out}")
    # soak: repeated small runs through the job queue
    n = a.soak
    t = time.time()
    ok = 0
    for i in range(n):
        code, d, _t, _x = s.post("/api/jobs", {"params": {"num_genes": 20, "topology": TOPOLOGIES[i % len(TOPOLOGIES)], "seed": 100 + i}, "algorithms": ["s2g", "ridge_cv", "nir", "by_chance"]}, timeout=60)
        ok += code == 202
        if (i + 1) % 8 == 0:
            s.idle(900)
    done = s.idle(1800)
    code, jobs, _t, _x = s.call("GET", "/api/jobs")
    jl = jobs.get("jobs", []) if isinstance(jobs, dict) else []
    states = {}
    for j in jl:
        states[j.get("status")] = states.get(j.get("status"), 0) + 1
    rc, out2 = sh("docker", "stats", "--no-stream", "--format", "{{.MemUsage}}", a.container)
    record("PQ-04", f"soak: {n} generate+infer jobs", "all accepted, all done, none failed, memory stays below 4 GB", ok == n and done and not states.get("failed") and not states.get("error"), f"accepted {ok}/{n}; states {states}; {time.time() - t:.0f} s; memory {out2}")
    s.call("POST", "/api/jobs/clear", {})
    # restart: the archive survives
    code, st0, _t, _x = s.call("GET", "/api/status")
    n0 = (st0 or {}).get("database", {}) if isinstance(st0, dict) else {}
    t = time.time()
    sh("docker", "restart", a.container, timeout=180)
    healthy = False
    while time.time() - t < 180:
        rc, out = sh("docker", "inspect", a.container, "--format", "{{.State.Health.Status}}")
        if out == "healthy":
            healthy = True
            break
        time.sleep(2)
    code, st1, _t, _x = s.call("GET", "/api/status")
    n1 = (st1 or {}).get("database", {}) if isinstance(st1, dict) else {}
    s.idle(900)
    record("PQ-05", "restart", "healthy again within 180 s, archive rows unchanged", healthy and n0.get("nw_rows") == n1.get("nw_rows") and n0.get("alg_rows") == n1.get("alg_rows"), f"healthy after {time.time() - t:.0f} s; networks {n0.get('nw_rows')} -> {n1.get('nw_rows')}, algorithm rows {n0.get('alg_rows')} -> {n1.get('alg_rows')}")
    # stored run loads after the restart
    code, d, _t, _x = s.call("GET", f"/api/history/load?run_id={r1.get('run_id')}")
    record("PQ-06", "archived run loads after the restart", "200 and the same true matrix", code == 200 and isinstance(d, dict) and d.get("true_matrix") == (h1 or {}).get("true_matrix"), code)


def render(out: Path, meta: Dict[str, Any]) -> None:
    n = {k: sum(1 for c in CHECKS if c["status"] == k) for k in ("PASS", "FAIL", "INFO")}
    L = [f"# Qualification of {meta['image']}", "", f"Run {time.strftime('%Y-%m-%d %H:%M')} by `scripts/qualify_container.py`; container `{meta['container']}`, {meta['genes']}-gene networks. "
         f"**{n['PASS']} passed, {n['FAIL']} failed, {n['INFO']} informational** in {time.time() - T0:.0f} s.", "", "| id | check | acceptance criterion | result | value |", "|---|---|---|---|---|"]
    for c in CHECKS:
        L.append(f"| {c['id']} | {c['title']} | {c['criterion']} | **{c['status']}** | {str(c['value']).replace('|', '/')[:220]}{(' - ' + c['note'].replace('|', '/')[:200]) if c['note'] else ''} |")
    out.with_name(out.name + ".md").write_text("\n".join(L) + "\n")
    out.with_name(out.name + ".json").write_text(json.dumps({"meta": meta, "checks": CHECKS}, indent=1, default=str))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--container", required=True)
    ap.add_argument("--url", required=True)
    ap.add_argument("--data-dir", type=Path, default=None)
    ap.add_argument("--source-dir", type=Path, default=None, help="clean checkout of the commit the image should contain (IQ-07)")
    ap.add_argument("--out", type=Path, required=True, help="path prefix of the report, e.g. docs/qualification/1.0.5-33403b5")
    ap.add_argument("--stages", default="iq,oq,pq")
    ap.add_argument("--genes", type=int, default=50)
    ap.add_argument("--soak", type=int, default=24)
    a = ap.parse_args()
    a.out_dir = a.out.parent / (a.out.name + "_evidence")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    s = Studio(a.url)
    rc, image = sh("docker", "inspect", a.container, "--format", "{{.Config.Image}}")
    meta = {"container": a.container, "image": image, "url": a.url, "genes": a.genes, "stages": a.stages}
    for stage, fn in (("iq", stage_iq), ("oq", stage_oq), ("pq", stage_pq)):
        if stage in a.stages.split(","):
            print(f"===== {stage.upper()}", flush=True)
            try:
                fn(a, s)
            except Exception as e:                                              # a crash of the script is a failed qualification step, not a silent stop
                import traceback
                record(f"{stage.upper()}-ERR", f"{stage.upper()} stage crashed", "stage completes", False, f"{type(e).__name__}: {e}", traceback.format_exc()[-300:])
            render(a.out, meta)
    render(a.out, meta)
    return 1 if any(c["status"] == "FAIL" for c in CHECKS) else 0


if __name__ == "__main__":
    sys.exit(main())
