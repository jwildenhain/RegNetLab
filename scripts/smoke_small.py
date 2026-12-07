"""Build-time smoke test of the small edition (REGNETLAB_EDITION=small): limits, allow-list, blocked endpoints, one simulation and inference."""
import json
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer

from grn_sim import edition
from grn_sim.web import server

assert edition.SMALL and edition.MAX_GENES == 30, edition.describe()
assert len(server.known_algorithms()) == len(edition.SMALL_ALGORITHMS) == 25
httpd = ThreadingHTTPServer(("127.0.0.1", 0), server.GRNWebHandler)
threading.Thread(target=httpd.serve_forever, daemon=True).start()
base = f"http://127.0.0.1:{httpd.server_address[1]}"


def call(path, body=None):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(), headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.status, json.load(r)
    except urllib.error.HTTPError as e:
        return e.code, json.load(e)


assert call("/api/status")[1]["edition"]["name"] == "small"
assert call("/api/simulate", {"num_genes": 31})[0] == 400
assert call("/api/perturbseq/realism")[0] == 403
assert call("/api/benchmark/dataset?id=norman")[0] == 403
assert call("/api/benchmark/dataset?id=ecoli_sos")[0] == 200
assert call("/api/simulate", {"mode": "benchmark_norman"})[0] == 400
status, sim = call("/api/simulate", {"num_genes": 30, "seed": 1})
assert status == 200, sim
status, res = call("/api/infer", {"algorithms": ["pearson", "genie3"]})
assert status == 200, res
assert call("/api/infer", {"algorithms": ["not_an_algorithm"]})[0] == 400
print("small edition smoke test passed")
